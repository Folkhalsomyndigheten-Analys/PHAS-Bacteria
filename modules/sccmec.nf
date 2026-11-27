/* spatyper: SCCmec typing module for Staphylococcus aureus
homepage: https://github.com/staphopia/staphopia-sccmec

input:
    tuple: sample name, assembly in fasta format, organism
    str: extra parameters
output:
    tuple: sample name, output in tsv format
    tuple: sample name, file for json, version file
*/
process sccmec {
    container "quay.io/biocontainers/staphopia-sccmec:1.0.0--hdfd78af_0"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_sccmec/"), emit: results
        tuple val(prefix), path("${prefix}_sccmec/${prefix}.tsv"), path("version.txt"), emit: for_json
    script:
    if( species =~ /Staphylococcus aureus/ )
        """
        mkdir "${prefix}_sccmec/"
        staphopia-sccmec \
            ${extra_params} \
            --assembly ${assembly} > "${prefix}_sccmec/${prefix}.tsv"
        cp .command.log "${prefix}_sccmec/${prefix}_sccmec.log"
        staphopia-sccmec --version >> version.txt
        """         
    else
        """
        echo "Sample is no Staphylococcus aureus"
        mkdir "${prefix}_sccmec/"
        touch "${prefix}_sccmec/${prefix}.tsv"
        touch version.txt
        """                            
}

