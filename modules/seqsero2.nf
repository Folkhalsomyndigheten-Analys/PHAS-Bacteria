/* SeqSero2: Salmonella serotype prediction from genome sequencing data
homepage: https://github.com/denglab/SeqSero2

input:
    tuple: sample prefix, assembly, organism (genus)
	str: extra parameters
output:
    folder with seqsero2 results
	tuple: sample name, file for json, version file
*/
process seqsero2 {
    container "quay.io/biocontainers/seqsero2:1.2.1--py_0"
    input:
		tuple val(prefix), path(assembly), val(genus)
		val(extra_params)
    output:
		tuple val(prefix), path("${prefix}_seqsero2_results"), emit: results
		tuple val(prefix), path("${prefix}_seqsero2_results/SeqSero_result.tsv"), path("version.txt"), emit: for_json
    script:
		if( genus =~ /Salmonella/ )
			"""
			mkdir -p "${prefix}_seqsero2_results"
			SeqSero2_package.py \
				${extra_params} \
				-i $assembly \
				-t 4 \
				-m k \
				-p ${task.cpus}\
				-d ${prefix}_seqsero2_results 
				
			SeqSero2_package.py -v > "version.txt"
			"""
		else
			"""
			echo "Sample is not Salmonella"
			mkdir -p "${prefix}_seqsero2_results"
			touch "${prefix}_seqsero2_results/SeqSero_result.tsv"
			touch "version.txt"
			"""	
}

