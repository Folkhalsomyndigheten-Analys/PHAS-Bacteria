/* read_qc: QC of reads with optional host filtering (Hostile)
   and contamination profiling (Kraken2 + Krona)

input:
    tuple: sample name, path to reads (.fastq.gz)
    str: either of 'illumina', 'ion' or 'nanopore'
    str: path to hostile index directory (optional; skip host filtering if empty)
    str: path to kraken2 database
    str: path to Krona taxonomy database
    bool: memory_mapping parameter for kraken2
    str: extra parameters
output:
    tuple: sample name, path to fastqc output (html report and zip files 
           containing the QC information)
    tuple: sample name, path to filtered reads
    tuple: sample name, path to Kraken 2 output (contamination) 
    tuple: sample name, path to Kraken 2 Krona output
    tuple: sample name, path to JSON files
*/

include {fastqc} from "../modules/fastqc.nf"
include {fastp} from "../modules/fastp.nf"
include {fastplong} from "../modules/fastplong.nf"
include {hostile} from "../modules/hostile.nf"
include {kraken2} from "../modules/kraken.nf"
include {kraken2_krona} from "../modules/krona.nf"
include {
    results2json as kraken2json;
    results2json as krona2json; 
    results2json as fastp2json; 
    results2json as fastplong2json; 
    results2json as hostile2json;
    results2json as fqc2json
} from "../modules/results2json.nf"
include {fastp_parser; fastplong_parser; hostile_parser} from "../modules/local/result_extractor.nf"

workflow read_qc {
    take:
        reads
        platform
        hostile_db
        kraken2_db
        krona_db
        memory_mapping
        extra_params
    main:
        // preprocessing
        if(platform == "ion") {
            qc = fastqc(reads, extra_params.fastqc)
            // trim quality, mean quality, min length
            fastp(reads, true, 20, 20, 50, extra_params.fastp)
            fastp2json(fastp.out.for_json, "fastp")
            trim_results = fastp_parser(fastp2json.out.json)
            trimmed_reads = fastp.out.reads
            single_end = true
            aligner = "bowtie2"
        } else if (platform == "illumina") {
            qc = fastqc(reads, extra_params.fastqc)
            fastp(reads, false, 30, 30, 50, extra_params.fastp)
            fastp2json(fastp.out.for_json, "fastp")
            trim_results = fastp_parser(fastp2json.out.json)
            trimmed_reads = fastp.out.reads
            single_end = false
            aligner = "auto"
        } else if (platform == "nanopore") {
            // pycoqc(samples)  // requires sequencing_summary.txt
            qc = fastqc(reads, extra_params.fastqc)
            // mean quality, qualified base quality, min length
            fastplong(reads, 5, 5, 1000, extra_params.fastplong)
            fastplong2json(fastplong.out.for_json, "fastplong")
            trim_results = fastplong_parser(fastplong2json.out.json)
            trimmed_reads = fastplong.out.reads
            single_end = true
            aligner = "auto"
        }

        // Convert fastqc results into JSON format
        // fastqc2json(qc.for_json, 'fastqc')
        // In this pipeline we don't want to keep fastqc results
        // just print the version
        fastqc2json_input = qc.for_json
            .map{res -> tuple(res[0], "${workflow.projectDir}/assets/empty_file.txt", file(res[2]))}

        fqc2json(fastqc2json_input, 'fastqc')

        // host filtering (optional — skipped in CI when --hostile_db is unset)
        if(hostile_db) {
            hostile(
                trimmed_reads,
                single_end,
                file(hostile_db),
                aligner,
                extra_params.hostile
            )
            hostile2json(hostile.out.for_json, "hostile")
            host_results = hostile_parser(hostile2json.out.json)
            reads_for_assembly = hostile.out.reads
        } else {
            log.warn "--hostile_db not provided. Skipping host filtering"
            reads_for_assembly = trimmed_reads
            host_results = null
        }

        // contamination check
        if(kraken2_db && krona_db) {
            kraken2(
                reads_for_assembly, 
                file(kraken2_db),
                memory_mapping,
                extra_params.kraken
            )
            kraken2json(kraken2.out.for_json, "kraken2")

            kraken2_krona(kraken2.out.report, file(krona_db), extra_params.krona)
            krona2json(kraken2_krona.out.for_json, "krona")

            contamination = kraken2.out.all
            krona_out = kraken2_krona.out.report
        } else {
            log.error("--kraken_db and/or --krona_db not provided. Exiting.")
            System.exit(1)
        }

        json_combined = kraken2json.out.json
            .join(fqc2json.out.json)
            .join(krona2json.out.json)
            .join(trim_results.json)

        if(hostile_db) {
            json_combined = json_combined.join(host_results.json)
        }
    emit:
        qc_results = qc.all
        filtered_reads = reads_for_assembly
        contamination = contamination
        krona = krona_out
        json = json_combined
}
