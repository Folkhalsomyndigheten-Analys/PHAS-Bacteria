/* legsta: sequence base typing (SBT) module for Legionella pneumophila
homepage: https://github.com/tseemann/legsta

input:
    tuple: sample name, assembly in fasta format, organism
    str: extra parameters
output:
    tuple: sample name, output in tsv format
    tuple: sample name, file for json, version file
*/
process legsta {
    container "quay.io/biocontainers/legsta:0.5.1--hdfd78af_2"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_legsta/"), emit: results
        tuple val(prefix), path("${prefix}_legsta/${prefix}_legsta.tsv"), path("version.txt"), emit: for_json
    script:
    if( species =~ /Legionella pneumophila/ )
        """
        mkdir -p "${prefix}_legsta"
        legsta \
            ${extra_params} \
            ${assembly} > "${prefix}_legsta/${prefix}_legsta.tsv"
        
        cp .command.log "${prefix}_legsta/${prefix}_legsta.log"
        legsta -v > version.txt
        """         
    else
        """
        echo "Sample is no Legionella pneumophila"
        mkdir "${prefix}_legsta"
        touch "${prefix}_legsta/${prefix}_legsta.tsv"
        touch version.txt
        """
}

