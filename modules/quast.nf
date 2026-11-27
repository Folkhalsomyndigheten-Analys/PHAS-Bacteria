/* quast: quality assessment tool for genome assemblies
homepage: http://quast.sourceforge.net/

input:
    tuple: sample name, path to reads (.fastq/.fastq.gz)
    tuple: sample name, path to assembly (.fasta)
    tuple: sample name, path to reference genome (.fasta or .fna, uncompressed
    or gzipped)
    str: platform (either of illumina, ion, or nanopore)
    str: extra parameters
output:
    tuple: sample name, quast output directory
    tuple: sample name, file for json, version file
*/
process quast {
    container "quay.io/biocontainers/quast:5.2.0--py39pl5321h2add14b_2"
    input:
        tuple val(prefix), path(reads), path(assembly), path(reference)
        val(platform)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_quast/"), emit: results
        tuple val(prefix), path("${prefix}_quast/transposed_report.tsv"), path("version.txt"), emit: for_json
    script:
        // add --split-scaffold if input is scaffolds
        def is_scaffold = "${assembly ==~ /[\w-]+scaffolds.fasta/}".toBoolean()
        def scaffold = is_scaffold ? "--split-scaffolds" : ""
        // reads input
        if("${platform ==~ /nanopore/}".toBoolean()) {
            input_reads = "--nanopore ${reads}"
        } else {
            if("${reads instanceof List}".toBoolean()) {
                input_reads = "--pe1 \"${reads[0]}\" --pe2 \"${reads[1]}\""
            } else {
                input_reads = "--single ${reads}"
            }
        }
        // reference input if exist
        def is_valid = ("${reference}" ==~ /.*fasta|.*fasta.gz|.*fna|.*fna.gz/)
        def input_reference = is_valid ? "-r ${reference}" : ""        
        """
        quast.py \
            ${extra_params} \
            --threads ${task.cpus} \
            $input_reference \
            $input_reads \
            ${assembly} \
            $scaffold \
            -o "${prefix}_quast"

        quast.py --version >> version.txt
        """                                 
}


