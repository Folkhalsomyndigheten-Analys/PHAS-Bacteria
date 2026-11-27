/* filter_variants:  Filters and keeps variants with PASS status. and above 
   certain QUAL value
homepage: 
    https://samtools.github.io/bcftools/

input:
    tuple: sample name, path to vcf file (.vcf)
    val: minimun variant quality
    val: minimun read depth value
    str: extra parameters
output:
    tuple: sample name, path to filtered vcf file (.vcf)
    tuple: sample name, path to failed vcf file (.vcf)
    tuple: sample name, file for json, version file
*/
process filter_variants {
    container "quay.io/biocontainers/bcftools:1.20--h8b25389_0"
    input:
        tuple val(prefix), path(vcf_file), path(index)
        val(min_variant_quality)
        val(min_read_depth)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_pass.vcf"), emit: pass
        tuple val(prefix), path("${prefix}_failed.vcf"), emit: failed
        tuple val(prefix), path("${prefix}_bcftools_filter_variants.json"), path("version.txt"), emit: for_json
    script:
        """
        bcftools view ${extra_params} -i 'INFO/DP>=${min_read_depth} || QUAL>=${min_variant_quality}' \
         ${vcf_file} > "${prefix}_pass.vcf"

        bcftools view ${extra_params} -e 'INFO/DP>=${min_read_depth} || QUAL>=${min_variant_quality}' \
         ${vcf_file} > "${prefix}_failed.vcf"

        bcftools --version | head -n 1 > version.txt

        # no output, write an empty json
        touch "${prefix}_bcftools_filter_variants.json"
        """
}

/* bcftools_consensus:  Create consensus sequence by applying VCF variants 
    to a reference fasta file and masking using the filter failed VCF.
homepage: 
    https://samtools.github.io/bcftools/

input:
    tuple: 
        sample name, 
        path to pass vcf file (.vcf.gz), 
        path to pass vcf index file (.vcf.gz.tbi), 
        path to failed vcf file (.vcf.gz), 
        path to failed vcf index file (.vcf.gz.tbi), 
        path to additional mask in bed format (.bed), 
        path to reference file (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to consensus fasta (.fasta)
    tuple: sample name, file for json, version file
*/
process bcftools_consensus {
    container "quay.io/biocontainers/bcftools:1.20--h8b25389_0"
    input:
        tuple val(prefix), path(pass_vcf), path(pass_vcf_index), path(failed_vcf), path(failded_vcf_index), path(bed_mask), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.fasta"), emit: consensus
        tuple val(prefix), path("${prefix}_bcftools_consensus.json"), path("version.txt"), emit: for_json
    script:
        """
        bcftools consensus \
            ${extra_params} \
            -f ${reference} \
            ${pass_vcf} \
            -m ${failed_vcf} \
            -m ${bed_mask} \
            -o "${prefix}_consensus.fasta"

        bcftools --version | head -n 1 > version.txt

        # no output, write an empty json
        touch "${prefix}_bcftools_consensus.json"
        """
}

/* bcftools_mpileup: Generate VCF or BCF containing genotype likelihoods for one 
    or multiple alignment (BAM or CRAM) files.
homepage: 
    https://samtools.github.io/bcftools/

input:
    tuple: sample prefix, path to sorted alignment (.bam) and index (.bai)
    tuple: reference prefix, path to reference (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to mpileup (.vcf)
    tuple: sample name, file for json, version file
*/
process bcftools_mpileup {
    container "quay.io/biocontainers/bcftools:1.20--h8b25389_0"
    input:
        tuple val(prefix), path(alignment), path(index)
        tuple val(ref_prefix), path(reference), path(reference_fai)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_mpileup.vcf"), emit: mpileup
        tuple val(prefix), path("${prefix}_mpileup.vcf"), path("version.txt"), emit: for_json
    script:
        """
        bcftools mpileup \
            ${extra_params} \
            -f ${reference} \
            ${alignment} \
            -o ${prefix}_mpileup.vcf
        
        bcftools --version | head -n 1 > version.txt
        """
}

/* bcftools_call: Variant calling from mpileup output. 
homepage:
    https://samtools.github.io/bcftools/bcftools.html#call

input:
    tuple: sample prefix, path to bcftools' mpileup output (.vcf)
    str: extra parameters
output:
    tuple: sample prefix, path to variants file (.vcf)
    tuple: sample name, file for json, version file
*/
process bcftools_call {
    container "quay.io/biocontainers/bcftools:1.20--h8b25389_0"
    input:
        tuple val(prefix), path(mpileup)
        val(extra_params)
    output:
        tuple val("${prefix}"), path("${prefix}_calls.vcf"), emit: calls
        tuple val(prefix), path("${prefix}_calls.vcf"), path("version.txt"), emit: for_json
    script:
        """
        bcftools call \
            ${extra_params} \
            -m -Ov \
            --ploidy 1 \
            -o ${prefix}_calls.vcf \
            ${mpileup}

        bcftools --version | head -n 1 > version.txt
        """
}

