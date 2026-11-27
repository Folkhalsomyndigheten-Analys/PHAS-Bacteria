/* unicycler_long_reads: create assembly from long reads
homepage: https://github.com/rrwick/Unicycler

input:
    tuple: sample name, path to long reads (.fastq)
    str: extra parameters
output:
    tuple: sample name, path to output folder
    tuple: sample name, path to longs reads assembly (.fasta)
    tuple: sample name, file for json, version file
*/
process unicycler_long_reads {
    container "quay.io/biocontainers/unicycler:0.5.0--py39h2add14b_1"
    input:
        tuple val(prefix), path(long_reads)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_long_reads"), emit: all
        tuple val(prefix), path("${prefix}_assembly.fasta"), emit: long_reads_assembly
        tuple val(prefix), path("${prefix}_unicycler.json"), path("version.txt"), emit: for_json
    script:
        """
        unicycler \
            ${extra_params} \
            -t ${task.cpus} \
            -l ${long_reads} \
            -o ${prefix}_long_reads
        cp ${prefix}_long_reads/assembly.fasta ${prefix}_assembly.fasta
        touch ${prefix}_unicycler.json
        unicycler --version 2>&1 | grep Unicycler > version.txt
        """
}

/* unicycler_hybrid: create hybrid assembly from short and long reads
homepage: https://github.com/rrwick/Unicycler

input:
    tuple: sample name, path to long reads, path to short reads (.fastq)
    (.fastq)
    str: extra parameters
output:
    tuple: sample name, path to output folder
    tuple: sample name, path to hybrid assembly (.fasta)
    tuple: sample name, file for json, version file
*/
process unicycler_hybrid {
    container "quay.io/biocontainers/unicycler:0.5.0--py39h2add14b_1"
    input:
        tuple val(prefix), path(long_reads), path(short_reads)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_hybrid"), emit: all
        tuple val(prefix), path("${prefix}_assembly.fasta"), emit: hybrid_assembly
        tuple val(prefix), path("${prefix}_unicycler.json"), path("version.txt"), emit: for_json
    script:
        def single_end = !("${short_reads instanceof List}".toBoolean())
        def input_reads = single_end ? "-s ${short_reads}" : "-1 ${short_reads[0]} -2 ${short_reads[1]}"
        """
        unicycler \
            ${extra_params} \
            -t ${task.cpus} \
            $input_reads \
            -l ${long_reads} \
            -o ${prefix}_hybrid
        cp ${prefix}_hybrid/assembly.fasta ${prefix}_assembly.fasta

        touch ${prefix}_unicycler.json
        unicycler --version 2>&1 | grep Unicycler > version.txt
        """
}

