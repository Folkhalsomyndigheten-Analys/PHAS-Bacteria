/* platon: plasmid contig classification and characterization
homepage: https://github.com/oschwengers/platon

input:
    tuple: sample name, path to assembly (.fasta), platon database
    str: extra parameters
output:
    tuple: sample name, platon output in tsv format
    tuple: sample name, file for json, version file
*/
process platon {
    container "quay.io/biocontainers/platon:1.7--pyhdfd78af_0"
    input:
        tuple val(prefix), path(assembly), path(database)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_platon/"), emit: results
        tuple val(prefix), path("${prefix}_platon/${prefix}_platon.json"), path("version.txt"), emit: for_json
    script:        
        """
        platon \
            ${extra_params} \
            --threads ${task.cpus} \
            --db ${database} \
            --prefix ${prefix}_platon \
            --output ${prefix}_platon \
            ${assembly} 

        # Platon sometimes fails to create output files when it produces this warning
        # WARNING - MAIN - no potential plasmid contigs!
        # In this case, we create an empty file to avoid errors in the next steps

        if [ ! -e "${prefix}_platon/${prefix}_platon.json" ]; then
            touch "${prefix}_platon/${prefix}_platon.json" #Creating a file
        fi

        platon --version >> version.txt
        """                               
}

/* platon_build_database: build platon database
homepage: https://github.com/oschwengers/platon

output:
    path: path to platon database
*/
process platon_build_database {
    container "quay.io/biocontainers/platon:1.7--pyhdfd78af_0"
    output:
        path("platon"), emit: db
    script:
        """
        wget https://zenodo.org/record/4066768/files/db.tar.gz
        tar -xzf db.tar.gz
        mv db platon
        rm db.tar.gz
        """
}

