/* rasusa: Randomly subsample sequencing reads to a specified coverage
homepage: https://github.com/mbhall88/rasusa#basic-usage

input:
    tuple: sample name, path to reads, number of bases to subsample to
    str: extra parameters
output:
    tuple: sample name, path to subsampled reads
    tuple: sample name, file for json, version file
*/
process rasusa {
    container "quay.io/biocontainers/rasusa:0.8.0--h031d066_0"
    input:
        tuple val(prefix), path(reads), val(bases)
        val(extra_params)
    output:
        tuple val(prefix), path("results/*"), emit: results
        tuple val(prefix), path("${prefix}_rasusa.json"), path("version.txt"), emit: for_json
    script:
        // determine single/paired end
        def single_end = !("${reads instanceof List}".toBoolean())
        // subsample if number of bases are bigger than 0
        if("${bases}" != "0") {
            String file_name = file("${reads[0]}").simpleName
            def file_ext = "${reads[0]}".replaceFirst(file_name, "")
            def cmd_output = single_end ? "-o \"results/${prefix}_subsampled${file_ext}\"" : "-o results/${prefix}_subsampled_1${file_ext} results/${prefix}_subsampled_2${file_ext}"
            """
            mkdir -p results
            rasusa \
                ${extra_params} \
                --input ${reads} \
                --bases ${bases} \
                --seed 123 \
                $cmd_output

            touch "${prefix}_rasusa.json"

            rasusa --version >> version.txt
            """
        } else {
            """
            touch "${prefix}_rasusa.json"
            touch version.txt
            mkdir -p results
            for f in ${reads} 
            do 
                cp "\$f" results/
            done
            """
        }
}

/* rasusa_number_of_reads: Randomly subsample sequencing reads to a specified coverage
homepage: https://github.com/mbhall88/rasusa#basic-usage

input:
    tuple: sample name, path to reads, number of bases to subsample to
    int: number of reads 
    str: extra parameters
output:
    tuple: sample name, path to subsampled reads
    tuple: sample name, file for json, version file
*/
process rasusa_number_of_reads {
    container "quay.io/biocontainers/rasusa:0.8.0--h031d066_0"
    input:
        tuple val(prefix), path(reads)
	    val(number_of_reads)
        val(extra_params)
    output:
        tuple val(prefix), path("*fastq"), emit: fastq
        tuple val(prefix), path("${prefix}_rasusa.json"), path("version.txt"), emit: for_json
    script:
	    """	
	    rasusa \
            ${extra_params} \
            --input ${reads} \
            --num ${number_of_reads} \
            --seed 123 \
            --output ${prefix}_subsampled${number_of_reads}.fastq

        touch "${prefix}_rasusa.json"

        rasusa --version >> version.txt
        """
}

