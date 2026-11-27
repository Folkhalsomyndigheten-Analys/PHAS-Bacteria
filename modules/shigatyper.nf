/* shigatyper:
https://github.com/CFSAN-Biostatistics/shigatyper

input:
    tuple: sample name, list of reads in fastq(.gz) format
    str: platform (illumina, iontorrent, nanopore)
    str: extra parameters

output: 
    tuple: sample name,  <PREFIX>.tsv, <PREFIX>-hits.tsv
    tuple: sample name,  <PREFIX>.tsv, version.txt
    tuple: sample name,  <PREFIX>-hits.tsv version.txt
*/
process shigatyper {
    container "quay.io/biocontainers/shigatyper:2.0.5--pyhdfd78af_0"
    input:
        tuple val(prefix), path(reads), val(species)
        val(platform)
        val(extra_params)
    output:
	    tuple val(prefix), path("${prefix}.tsv"), path("${prefix}-hits.tsv"), emit: results
        tuple val(prefix), path("${prefix}.tsv"), path("version.txt"), emit: for_json
        tuple val(prefix), path("${prefix}-hits.tsv"), path("version.txt"), emit: for_json_gene

    script:
        def input_reads = reads instanceof List ? "--R1 ${reads[0]} --R2 ${reads[1]}" : "--SE ${reads}"
        def platform_option = platform == "nanopore" ? "--ont" : ""
        if( species =~ /Shigella/ )
        """
        touch ${prefix}.tsv
        touch ${prefix}-hits.tsv

        shigatyper  \
            $input_reads \
            ${extra_params}  \
            $platform_option \
            -n ${prefix} \
            -o ./ \
        
        shigatyper --version | head -1 >> version.txt

        """
        else if (species =~  /Escherichia coli/)
             """
        touch ${prefix}.tsv
        touch ${prefix}-hits.tsv
        shigatyper  \
            $input_reads \
            ${extra_params}  \
            $platform_option \
            -n ${prefix} \
            -o ./ \
        
        shigatyper --version | head -1 >> version.txt

        """
        else
        """
        echo "Sample is no Shigella nor Escherichia coli species, skipping shigatyper"
        touch ${prefix}.tsv
        touch ${prefix}-hits.tsv
        touch version.txt
        """
}

