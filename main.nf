#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Import processes
include {sort_and_index; bam_to_fastq} from "./modules/samtools.nf"
include {report} from "./modules/local/report.nf"
include {result_json; clean_json} from "./modules/result_json.nf"
include {primary_result; secondary_result; sqs; lqs} from "./modules/local/result_extractor.nf"

// Import workflows
include {dispatch_inputs} from "./workflows/sanitise_inputs.nf"
include {read_qc} from "./workflows/read_qc.nf"
include {subsampling} from "./workflows/subsampling.nf"
include {simple_assembly} from "./workflows/simple_assembly.nf"
include {hybrid_assembly} from "./workflows/hybrid_assembly.nf"
include {assembly_qc} from "./workflows/assembly_qc.nf"
include {get_species} from "./workflows/get_species.nf"
include {annotation} from "./workflows/annotation.nf"
include {variant_calling} from "./workflows/variant_calling.nf"

// Species specific workflows
include {species_specific} from "./workflows/species_specific.nf"

include {results2json as samtools2json} from "./modules/results2json.nf"
include {recast; recast_collect_csv} from "./modules/recast.nf"
include {results2json as recast2json} from "./modules/results2json.nf"

// Main workflow
workflow {
 
    // Create output folder if not specified 
    if(!params.output) {
        def file = new File("./results")
        file.mkdir()
        log.warn("No output path provided, results will be written to ./results")
    }

    // input handling
    if (params.input) {
        input_to_dispatch = params.input
    } else {
        log.error("Please provide --input with a path to reads or a csv file. Exiting")
        System.exit(1)
    }

    // TODO all checks should be here, db, etc

    dispatch_inputs(input_to_dispatch, params.platform, params.split_fastq)
    //sample_name = dispatch_inputs.out.sample_name
    //run_id = dispatch_inputs.out.sample_id

    // combine input channels if hybrid data was provided
    if (params.platform ==~ /hybrid.*/ ) {
        input = dispatch_inputs.out.long_reads
            .combine(dispatch_inputs.out.short_reads, by: 0)
    } else if (params.platform ==~ /illumina/ | params.platform ==~ /ion/) {
        input = dispatch_inputs.out.short_reads
    } else if (params.platform ==~ /nanopore/) {
        input = dispatch_inputs.out.long_reads
    }

    // convert to fastq if needed
    if(params.bam_input) {
        if(params.platform ==~ /illumina/) {
            sort_and_index(input)
            bam_to_fastq(sort_and_index.out.aln_sort_on_name, "PE", params.extra.bam_to_fastq)
        } else {
            bam_to_fastq(input, "SE", params.extra.bam_to_fastq)
        }
        samples = bam_to_fastq.out.fastq
        samtools2json(bam_to_fastq.out.for_json, "samtools")
    } else {
        samples = input
    }

    // Read QC & assembly
    if (params.platform ==~ /illumina/ | params.platform ==~ /ion/ | params.platform ==~ /nanopore/) {
        read_qc(
            samples, 
            params.platform, 
            params.hostile_db, 
            params.kraken_db, 
            params.krona_db,
            params.memory_mapping,
            params.extra
        )
        if (params.subsampling) {
            subsampling(read_qc.out.filtered_reads, params.extra, params.subsample_cov)
            reads_for_assembly = subsampling.out.reads
        } else {
            reads_for_assembly = read_qc.out.filtered_reads
        }
        simple_assembly(
            reads_for_assembly,
            params.platform,
            Channel.from(params.medaka_model),
            params.extra
        )
        contamination = read_qc.out.contamination
        contamination_krona = read_qc.out.krona
        qc_results = read_qc.out.qc_results
        assembly = simple_assembly.out.assembly
        assembly_json = simple_assembly.out.json
    } else if (params.platform ==~ /hybrid.*/ ) {
        hybrid_assembly(
            samples,
            params.platform,
            params.hostile_db, 
            params.kraken_db, 
            params.krona_db,
            params.extra
        )
        reads_for_assembly = hybrid_assembly.out.shortreads
        contamination = hybrid_assembly.out.contamination
        contamination_krona = hybrid_assembly.out.krona
        qc_results = hybrid_assembly.out.qc
        assembly = hybrid_assembly.out.assembly
    } else {
        log.error("--platform not one of ['ion', 'illumina', 'nanopore', 'hybrid']. Exiting")
        System.exit(1)
    }

    // Reference genome
    def empty_file = file("empty_file")
    if(params.referenceseeker_db && params.taxonomy_db) {
        get_species(
            assembly, 
            params.referenceseeker_db, 
            params.taxonomy_db,
            "${workflow.projectDir}/empty_file",
            params.extra
        )
    } else {
        log.error("--referenceseeker_db and/or --taxonomy_db not provided. Exiting")
        System.exit(1)
    }

    // Assembly QC
    if(params.busco_db) {
        assembly_qc(
            reads_for_assembly,
            assembly, 
            get_species.out.reference,
            params.busco_db,
            params.busco_lineage,
            params.platform,
            params.extra
        )
    } else {
        log.error("--busco_db not provided. Exiting")
        System.exit(1)
    }
    
    // create empty channels in case of failure
    sample_prefix = assembly_qc.out.results
        .map{ tuple -> tuple[0]}

    // Annotation
    if(params.bakta_db && params.platon_db && params.amrfinder_db) {
        annotation(
            assembly, 
            params.bakta_db, 
            get_species.out.species, 
            params.platon_db, 
            params.amrfinder_db,
            params.extra
            
        )
    } else {
        log.error("one of annotation databases missing. Exiting")
        System.exit(1)
    }

    // Variant calling
    variant_calling(
        reads_for_assembly, 
        file(params.point_mutations_reference), 
        params.extra
    )

    // TODO check strategy for failed annotation runs
    amrfinderplus_ch = annotation.out.amrfinderplus_results
    bakta_ch = annotation.out.bakta_results
    mlst_ch = annotation.out.mlst_results
    platon_ch = annotation.out.platon_results
   
    // Agent specific analysis
    species_specific(
        assembly,
        reads_for_assembly,
        get_species.out.species,
        get_species.out.genus,
        params.ectyper_typing_coverage_cutoff,
        params.ectyper_typing_identity_cutoff,
        params.tbprofiler_db,
        params.extra
    )

    // Process extra data for json
    /*
    v2.0 doesn't produce any results for extra
    The next lines show how to do it in case of future implementation

    process_extra(species_specific.out.json
        .map{list -> tuple(list[0], file("no_extra_file"))}
        .join(read_qc.out.fastqc_json))
    */

    extra_ch = assembly_qc.out.results
        .map{list -> tuple(list[0], file("no_extra_file"))}

    // Create a channel with the jsons from all subworkflows
    for_json = assembly_qc.out.json
        .join(assembly_json)
        .join(read_qc.out.json)
        .join(get_species.out.json)
        .join(annotation.out.json)
        .join(species_specific.out.json)
        .join(variant_calling.out.json)
    
    if(params.bam_input) {
        for_json = for_json.join(samtools2json.out.json)
    }

    // Read-based MLST (RECAST): recast_schema_root (S3 or local parent) + recast_schema_date (YYYY-MM-DD);
    // catalog staged as path; task lists folders, resolves species, syncs/copies only one schema.
    if (params.recast_schema_root && params.recast_schema_date) {
        def recast_catalog = params.recast_schema_catalog?.trim()
            ? params.recast_schema_catalog
            : "${workflow.projectDir}/assets/pubmlst_schema_list.csv"
        def recast_cat_f = file(recast_catalog, checkIfExists: false)
        recast_input = reads_for_assembly.join(get_species.out.species, by: 0)
            .combine(Channel.value(recast_cat_f))
        recast(
            recast_input,
            params.recast_schema_root,
            params.recast_schema_date,
            params.platform,
            params.extra.recast,
        )
        recast2json(recast.out.for_json, "recast")
        for_json = for_json.join(recast2json.out.json)
        recast_collect_csv(recast.out.json.map { it[1] }.collect())
    } else if (params.recast_schema_base) {
        log.error("recast_schema_base is no longer used. Set recast_schema_root (e.g. s3://bucket/PubMLST_schemas) and recast_schema_date (e.g. 2025-12-02). See modules/recast.nf.")
        System.exit(1)
    }

    // map all the channels into a tuple with prefix and the json paths
    json_input = for_json
        .map{list -> tuple(list[0], list[1..-1])}

    // extract run results
    // primary and secondary results
    primary_result(mlst_ch)
    secondary_result(amrfinderplus_ch)

    // SQS scores, get only the zip files for SQS
    fastqc_zip = qc_results
        .map{prefix,bfiles -> tuple(prefix,bfiles.findAll{it.extension.endsWith('zip')})}

    sqs(fastqc_zip)

    // LQS score
    lqs(assembly_qc.out.results)

    // Result summary in JSON format
    result_json(
        json_input
            .join(get_species.out.species)
            .join(primary_result.out)
            .join(secondary_result.out)
            .join(sqs.out)
            .join(lqs.out)
            .join(extra_ch), 
        "${workflow.projectDir}/assets/core.json",
        params.sample_name,
        params.run_name,
        params.platform,
        workflow.manifest.name,
        workflow.manifest.version,
        )
    
    clean_json(result_json.out.json, "${workflow.projectDir}/assets/column_types.json")
  
    report(
        file("${workflow.projectDir}/assets/bacteria_report.Rmd"), 
        file("${workflow.projectDir}/assets/styles.css"), 
        clean_json.out.json.join(contamination_krona)
    )
    report.out.view{"REPORT: $it"}
}
