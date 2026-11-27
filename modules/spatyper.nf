/* spatyper: spa typing module for Staphylococcus aureus
homepage: https://github.com/HCGB-IGTP/spaTyper

input:
    tuple: sample name, assembly in fasta format, organism
    str: extra parameters
output:
    tuple: sample name, output in tsv format
    tuple: sample name, file for json, version file
*/
process spatyper {
    container "quay.io/biocontainers/spatyper:0.3.3--pyhdfd78af_3"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_spatyper/"), emit: results
        tuple val(prefix), path("${prefix}_spatyper/${prefix}.tsv"), path("version.txt"), emit: for_json
    script:
        if( species =~ /Staphylococcus aureus/ )
            """
            mkdir "${prefix}_spatyper/"
            spaTyper \
                ${extra_params} \
                -f ${assembly} \
                --output "${prefix}_spatyper/${prefix}.tsv"
            
            cp .command.log "${prefix}_spatyper/${prefix}_spatyper.log"
            spaTyper --version >> version.txt
            """         
        else
            """
            echo "Sample is no Staphylococcus aureus"
            mkdir "${prefix}_spatyper"
            touch "${prefix}_spatyper/${prefix}.tsv"
            touch version.txt
            """                            
}

