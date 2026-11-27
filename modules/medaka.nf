/* medaka_polishing: Create consensus sequences and variant calls from nanopore 
sequencing data using neural networks
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads and draft assembly in fasta or fastq format
    str: extra parameters
output:
    tuple: sample name, assembly in fasta format
    tuple: sample name, file for json, version file
*/
process medaka_polishing {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(reads), path(assembly), val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_assembly.fasta"), emit: assembly
        tuple val(prefix), path("${prefix}_medaka_polishing.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka_consensus \
            ${extra_params} \
            -i "${reads}" \
            -d "${assembly}" \
            -m ${model} \
            -o "${prefix}_results" \
            -t ${task.cpus}
        mv "${prefix}_results/consensus.fasta" "${prefix}_assembly.fasta"
        rm -rf "${prefix}_results"
        touch "${prefix}_medaka_polishing.json"
        medaka --version > version.txt
        """
}

/* medaka_polishing_with_label: As medaka_polishing but with an additional label to add to the output file
input:
    tuple: sample name, reads, label and draft assembly in fasta or fastq format
    str: extra parameters
output:
    tuple: sample name, assembly in fasta format 
    tuple: sample name, file for json, version file
*/
process medaka_polishing_with_label {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(reads), val(label), path(assembly),val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_${label}_assembly.fasta"), emit: assembly
        tuple val(prefix), path("${prefix}_medaka_polishing.json"), path("version.txt"), emit: for_json        
    script:
        """
        medaka_consensus \
            ${extra_params} \
            -i "${reads}" \
            -d "${assembly}" \
            -m ${model} \
            -o "${prefix}_results" \
            -t ${task.cpus}

        mv "${prefix}_results/consensus.fasta" "${prefix}_${label}_assembly.fasta"
        rm -rf "${prefix}_results"
        touch "${prefix}_medaka_polishing.json"
        medaka --version > version.txt
        """
}

/* medaka_consensus: Create consensus sequences from nanopore 
sequencing data using neural networks
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads and draft assembly in bam format
    str: extra parameters
output:
    tuple: sample name, consensus in hdf format 
    tuple: sample name, file for json, version file
*/
process medaka_consensus {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(alignment), path(index), val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.hdf"), emit: assembly
        tuple val(prefix), path("${prefix}_medaka_consensus.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka consensus \
            ${extra_params} \
            --model ${model} \
            --threads ${task.cpus} \
            "${alignment}" \
            "${prefix}_consensus.hdf"
        touch "${prefix}_medaka_consensus.json"
        medaka --version > version.txt
        """
}

/* medaka_consensus_to_vcf: Create variant calls from nanopore 
sequencing data 
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, consensus assembly in hdf format
    str: extra parameters
output:
    tuple: sample name, variant calling in vcf format 
    tuple: sample name, file for json, version file
*/
process medaka_consensus_to_vcf {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(consensus), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.vcf"), emit: consensus
        tuple val(prefix), path("${prefix}_medaka_variant.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka variant \
            ${extra_params} \
            "${reference}" \
            "${consensus}" \
            "${prefix}_consensus.vcf"
        touch "${prefix}_medaka_variant.json"
        medaka --version > version.txt
        """
}

/* medaka_haploid_variant: Haploid variant calling
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads in fasta or fastq format, reference genome in 
    fasta format, model
    str: extra parameters
output:
    tuple: sample name, result files 
    tuple: sample name, file for json, version file
*/
process medaka_haploid_variant {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(reads), path(reference), val(model)
        val(extra_params)
    output: 
        tuple val(prefix), path("${prefix}/*"), emit: results
        tuple val(prefix), path("${prefix}_medaka_haploid_variant.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka_haploid_variant \
            ${extra_params} \
            -t ${task.cpus} \
            -i "${reads}" \
            -r "${reference}" \
            -m "${model}" \
            -o "${prefix}"
        touch "${prefix}_medaka_haploid_variant.json"
        medaka --version > version.txt
        """
}

/* medaka_annotate: annotate vcf with read support
homepage: https://github.com/nanoporetech/medaka
homepage: 

input:
    tuple: sample name, calls in vcf format, reference in fasta format, alignments in bam format
    str: extra parameters
output:
    tuple: sample name, annotated calls in vcf format
    tuple: sample name, file for json, version file
*/
process medaka_annotate {
    container "quay.io/biocontainers/medaka:1.11.3--py310h87e71ce_0"
    input:
        tuple val(prefix), path(vcf), path(reference), path(alignment), path(index)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.annot.vcf"), emit: vcf
        tuple val(prefix), path("${prefix}_medaka_annotate.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka tools annotate \
            ${extra_params} \
            "${vcf}" "${reference}" "${alignment}" "${prefix}.annot.vcf"
        touch "${prefix}_medaka_annotate.json"
        medaka --version > version.txt
        """
}

