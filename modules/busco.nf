/* busco: quantitative assessment of genome assembly
homepage: http://busco.ezlab.org/

input:
    tuple: sample name, assembly in fasta format
    path: path to database
    val: lineage dataset
    str: extra parameters
output:
    tuple: sample name, busco output directory
    tuple: sample name, file for json, version file
*/
process busco {
    container "quay.io/biocontainers/busco:5.7.0--pyhdfd78af_1"
    input: 
        tuple val(prefix), path(assembly)
        path(database)
        val(lineage)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_busco/"), emit: results
        tuple val(prefix), path("${prefix}_busco/short_summary*${prefix}_busco.json"), path("version.txt"), emit: for_json
    script:
        // set lineage
        def lineage_cmd = (lineage ==~ /auto/) ? "--auto-lineage-prok" : "--lineage_dataset ${lineage}"
        
        """
        busco \
            ${extra_params} \
            --cpu "${task.cpus}" \
            --in ${assembly} \
            --out "${prefix}_busco" \
            --mode genome \
            $lineage_cmd \
            --download_path "${database}" \
            --offline

        busco --version >> version.txt
        """
}

/* busco_build_database: build the prokaryotic and viral busco databases
homepage: http://busco.ezlab.org/

output:
    tuple: sample name, busco output directory
*/
process busco_build_database {
    container "quay.io/biocontainers/busco:5.7.0--pyhdfd78af_1"
    output:
        path("busco"), emit: db
    script:
        """
        busco --download_path busco --download prokaryota
        # busco --download_path busco --download eukaryota
        busco --download_path busco --download virus
        """
}

