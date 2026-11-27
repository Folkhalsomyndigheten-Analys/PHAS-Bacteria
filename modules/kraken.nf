/* kraken2: a system for assigning taxonomic labels to short DNA sequences
homepage: https://github.com/DerrickWood/kraken2/wiki

input:
    tuple: sample name, list of reads in fastq(.gz) format
    str:  path to kraken database
    bool: allow memory mapping of the DB
    str: extra parameters
output:
    tuple: sample name, path to kraken output 
    tuple: sample name, path to kraken report output
    tuple: sample name, file for json, version file
*/
process kraken2 {
    container "quay.io/biocontainers/kraken2:2.1.3--pl5321hdcf5f25_0"
    input:
        tuple val(prefix), path(reads)
        path(database)
        val(memory_mapping)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_kraken2/"), emit: all
        tuple val(prefix), path("${prefix}_kraken2/${prefix}_kraken2_report"), emit: report
        tuple val(prefix), path("${prefix}_kraken2/${prefix}_kraken2_report.tsv"), path("version.txt"), emit: for_json
    script:
        def paired_end = "${reads instanceof List}".toBoolean()
        def input_reads = paired_end ? "--paired ${reads[0]} ${reads[1]}" : "${reads}"
        def mem_mapping = memory_mapping ? "--memory-mapping" : ""
        """
        mkdir -p ${prefix}_kraken2
        kraken2 \
            ${extra_params} \
            --threads ${task.cpus} \
            --db ${database} \
            --use-names \
            $mem_mapping \
            --report ${prefix}_kraken2/${prefix}_kraken2_report \
            --output ${prefix}_kraken2/${prefix}_kraken2.tsv \
            $input_reads

        cp .command.log ${prefix}_kraken2/${prefix}_kraken2.log
        kraken2 --version | head -n 1 > version.txt

        # add header to the report
        echo -e "percentage_fragments_covered\tnumber_fragments_covered\tnumber_fragments_assigned\trank_code\ttax_id\tscientific_name" | \
            cat - ${prefix}_kraken2/${prefix}_kraken2_report > ${prefix}_kraken2/${prefix}_kraken2_report.tsv
        """                                 
}
