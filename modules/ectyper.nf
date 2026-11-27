/* ectyper: serotyping module for Escherichia coli
homepage: https://github.com/phac-nml/ecoli_serotyping

input:
    tuple: sample name, assembly in fasta format, organism
    int: typing_coverage_cutoff
    int: typing_identity_cutoff
    str: extra parameters
output:
    tuple: sample name, output in tsv format
    tuple: sample name, file for json, version file
*/
process ectyper {
    container "quay.io/biocontainers/ectyper:1.0.0--pyhdfd78af_1"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(typing_coverage_cutoff)
        val(typing_identity_cutoff)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_ectyper/"), emit: results
        tuple val(prefix), path("${prefix}_ectyper/${prefix}.tsv"), path("version.txt"), emit: for_json
    script:
        if( species =~ /Escherichia coli/ )
            """
            ectyper \
                ${extra_params} \
                -c ${task.cpus} \
                -i ${assembly} \
                -opcov ${typing_coverage_cutoff} -hpcov ${typing_coverage_cutoff} \
                -opid ${typing_identity_cutoff} -hpid ${typing_identity_cutoff} \
                -s \
                -o ectyper
            
            mv ectyper/output.tsv "ectyper/${prefix}.tsv"
            cp .command.log "ectyper/${prefix}_ectyper.log"
            mv ectyper "${prefix}_ectyper"
            ectyper -V >> version.txt
            """         
        else
            """
            echo "Sample is no Escherichia coli"
            mkdir "${prefix}_ectyper"
            touch "${prefix}_ectyper/${prefix}.tsv"
            touch version.txt
            """                            
}

