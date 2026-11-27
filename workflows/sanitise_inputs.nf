/* dispatch_inputs: return reads Channels from paths/manifests

input:
    path: path to reads or to manifest
    str: either of 'illumina', 'ion', 'nanopore', 'hybrid_single', 'hybriud_paired'
    bool: fastq files splitted
output:
    tuple: id, short reads
    tuple: id, long reads
*/

include {concatenate} from "../modules/local/concatenate.nf"

workflow dispatch_inputs {
    take:
        input
        platform
        split_fastq 
    main:
        if (input ==~ /.*csv/) {
            if (platform !in ["illumina", "ion", "nanopore", "hybrid_single", "hybrid_paired"]) {
                log.error("--platform not one of ['illumina', 'ion', 'nanopore', 'hybrid_single', 'hybrid_paired']. Exiting")
                System.exit(1)
            } else {
                // nanopores with splitted fasta files
                if(split_fastq && platform == "nanopore") {
                    short_reads = ""
                    csv_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{ row-> tuple(row.id, file(row.split_reads + "/*.fastq.gz"))}
                    concatenate(csv_reads)
                    long_reads = concatenate.out.fastq
                } else {   
                    short_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_short_reads(it)}
                    long_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_long_reads(it)}
                }

                csv_nrows = get_nrows(input)
                if(csv_nrows > 2) {
                    if(params.sample_name != "") {
                        log.error("--sample_name is not supported in batch mode. Exiting")
                        System.exit(1)
                    }

                } 
            }

        // TODO temporary disabling non manifest runs until we figure out a safe way to handle this
        // } else if (input ==~ /.*fastq/ | input ==~ /.*fastq.gz/ | input ==~ /.*bam/) {
        //     // reads to channels
        //     if (platform == "illumina") {
        //         short_reads = Channel
        //             .fromFilePairs(input)
        //         long_reads = ""
        //         single_sample_name = short_reads.map{ tuple -> tuple[0]}
        //         single_sample_id = short_reads.map{ tuple -> tuple[0]}
        //     } else if (platform == "ion") {
        //         short_reads = Channel
        //             .fromPath(input)
        //             .map{ file -> tuple(file.simpleName, file)}
        //         long_reads = ""
        //         single_sample_name = short_reads.map{ tuple -> tuple[0]}
        //         single_sample_id = short_reads.map{ tuple -> tuple[0]}
        //     } else if (platform == "nanopore") {
        //         short_reads = ""
        //         long_reads = Channel
        //             .fromPath(input)
        //             .map{ file -> tuple(file.simpleName, file)}
        //         single_sample_name = long_reads.map{ tuple -> tuple[0]}
        //         single_sample_id = long_reads.map{ tuple -> tuple[0]}
        //     } else if (platform == /hybrid.*/) {
        //         log.error("--platform hybrid_* are not supported when providing file paths. Please provide a manifest file")
        //         System.exit(1)
        //     } else {
        //         log.error("--platform not one of ['illumina', 'ion', 'nanopore']. Exiting")
        //         System.exit(1)
        //     }

        //     if(params.sample_name == "") {
        //         sample_name = single_sample_name
        //     } else {
        //         sample_name = params.sample_name
        //     }

        } else {
            log.error("Something went wrong during input parsing. Please provide files with the supported file extensions")
            System.exit(1)
        }
    emit:
        short_reads  // tuple val(id), reads, may be paired-end; or None
        long_reads  // tuple val(id), reads; or None
}

// functions for manifest input handling
def get_short_reads(LinkedHashMap row) {
    def short_reads = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.reads) {
            short_reads = [row.id, file(row.reads)]
        } else if (row.forward && row.reverse) {
            short_reads = [row.id, [file(row.forward), file(row.reverse)]]
        } else {
            short_reads = ""
        }
    }
    return short_reads
}

def get_long_reads(LinkedHashMap row) {
    def long_reads = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.long_reads) {
            long_reads = [row.id, file(row.long_reads)]
        } else {
            long_reads = ""
        }
    }
    return long_reads
}

// Count the rows of a file
def get_nrows(filePath) {
    File file = new File(filePath)
    def nrows = file.readLines().size()
    return nrows
}