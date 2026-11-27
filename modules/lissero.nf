/* lissero:
input:
    tuple: sample name, list of reads in fasta format
    str: extra parameters

output: 
    tuple: sample name,  <PREFIX>._lissero.tsv
*/
process lissero {
    container "quay.io/biocontainers/lissero:0.4.9--py_0"
    input:
        tuple val(prefix), path(reads), val(species)
        val(extra_params)
    output:
	    tuple val(prefix), path("${prefix}_lissero.tsv"), emit: results
        tuple val(prefix), path("${prefix}_lissero.tsv"), path("version.txt"), emit: for_json
    script:
        
        if( species =~ /Listeria monocytogenes/ )

        """
        lissero \
            ${reads} \
            ${extra_params} > ${prefix}_lissero.tsv \
        
        lissero --version | head -1 >> version.txt

        """   else
        """
        echo "Sample is no Listeria"
        touch ${prefix}_lissero.tsv
        touch version.txt
        """
}

