/* hybrid_assembly: creates hybrid assembly using long and short reads

input:
    path: path to manifest file
    str: sequencing platform 
    path: path to hostile index directory (optional)
    path: path to kraken2 database
    path: path to krona database
    str: extra parameters
output:
    tuple: sample name, path filtered short reads
    tuple: sample name, path filtered long reads
    tuple: sample name, path to QC:ed short reads
    tuple: sample name, path to contamination results from short reads
    tuple: sample name, path to krona results from short reads
    tuple: sample name, path to hybrid assembly 
    tuple: sample name, path to all unicycler output
    tuple: sample name, path to json files
*/

include {unicycler_hybrid} from "../modules/unicycler.nf"
include {prefix_file} from "../modules/local/prefix_file.nf"
include {read_qc as sr_qc; read_qc as lr_qc} from "./read_qc.nf"
include {subsampling as sr_subsampling; subsampling as lr_subsampling} from "./subsampling.nf"
include {results2json as unicycler2json} from "../modules/results2json.nf"

workflow hybrid_assembly {
    take:
        samples
        platform
        hostile_db
        kraken2_db
        krona_db
        extra_params
    main:
        // Create reads channels
        // tuple(row.id, file(row.long_reads), file(row.short_reads_1))
        // tuple(row.id, file(row.long_reads), [file(row.short_reads_1), file(row.short_reads_2)])
        short_reads = samples
            .map{ id, long_reads, short_reads -> [id, short_reads] }
        long_reads = samples
            .map{ id, long_reads, short_reads -> [id, long_reads] }

        // get short reads platform
        if (platform == "hybrid_single") {
            platform = "ion"
        } else if (platform == "hybrid_paired") {
            platform = "illumina"
        } else {
            log.error("unsupported --platform. Chose one of ['hybrid_single', 'hybrid_paired']")
            System.exit(1)
        }

        // Reads QC
        sr_qc(
            short_reads,
            platform,
            hostile_db,
            kraken2_db,
            krona_db,
            params.memory_mapping,
            extra_params
        )
        lr_qc(
            long_reads,
            "nanopore",
            hostile_db,
            kraken2_db,
            krona_db,
            params.memory_mapping,
            extra_params
        )
        if (params.subsampling) {
            sr_subsampling(sr_qc.out.filtered_reads, extra_params, params.subsample_cov)
            shortreads_filtered = sr_subsampling.out.reads
            lr_subsampling(lr_qc.out.filtered_reads, extra_params, params.subsample_cov)
            longreads_filtered = prefix_file("lr", lr_subsampling.out.reads)
        } else {
            shortreads_filtered = sr_qc.out.filtered_reads
            longreads_filtered = prefix_file("lr", lr_qc.out.filtered_reads)
        }

        // assembly
        unicycler_hybrid(longreads_filtered.join(shortreads_filtered), extra_params.unicycler_hybrid)
        unicycler2json(unicycler_hybrid.out.json, "unicycler")
    emit:
        shortreads = shortreads_filtered
        longreads = longreads_filtered
        qc = sr_qc.out.qc_results
        contamination = sr_qc.out.contamination
        krona = sr_qc.out.krona
        assembly = unicycler_hybrid.out.hybrid_assembly
        assembly_all = unicycler_hybrid.out.all
        json = unicycler2json.out.json
}
