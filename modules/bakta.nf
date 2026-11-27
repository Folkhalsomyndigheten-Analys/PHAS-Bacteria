/* bakta: rapid & standardized annotation of bacterial genomes & plasmids
homepage: https://github.com/oschwengers/bakta

input:
    tuple: sample name, assembly in fasta format, 
    path: bakta database
    str: extra parameters
output:
    tuple: sample name, bakta output directory
    tuple: sample name, file for json, version file
*/
process bakta {
    container "quay.io/biocontainers/bakta:1.9.3--pyhdfd78af_0"
    input:
        tuple val(prefix), path(assembly)
        path(database)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_bakta/"), emit: results
        tuple val(prefix), path("${prefix}_bakta/${prefix}_bakta.json"), path("version.txt"), emit: for_json
    script:        
        """
        bakta \
            ${extra_params} \
            --keep-contig-headers \
            --threads "${task.cpus}" \
            --db "${database}" \
            --prefix "${prefix}_bakta" \
            --output "${prefix}_bakta" \
            "${assembly}"

        bakta --version >> version.txt
        cat "${prefix}_bakta/${prefix}_bakta.txt" | grep Database >> version.txt
        """                                 
}

/* bakta_build_database: dowoad and build the bakta database
homepage: https://github.com/oschwengers/bakta

output:
    path: path to the bakta database
*/
process bakta_build_database {
    container "quay.io/biocontainers/bakta:1.9.3--pyhdfd78af_0"
    output:
        path("bakta"), emit: bakta_db
    script:
        """
        mkdir -p bakta && cd bakta
        wget -q https://zenodo.org/record/7669534/files/db.tar.gz
        tar -xzf db.tar.gz
        rm db.tar.gz
        amrfinder_update --force_update --database db/amrfinderplus-db/
        """
}

