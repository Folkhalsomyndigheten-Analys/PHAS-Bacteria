/* mlst: Scan contig files against traditional PubMLST typing schemes
homepage: https://github.com/tseemann/mlst

input:
    tuple: sample name, assembly in fasta format, assigned species,
        path to mlst database
    str: extra parameters
output:
    tuple: sample name, folder with mlst results
    tuple: sample name, file for json, version file
*/
process mlst {
    container "quay.io/biocontainers/mlst:2.35.0--hdfd78af_0"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output: 
        tuple val(prefix), path("${prefix}_mlst/"), emit: results
        tuple val(prefix), path("${prefix}_mlst/${prefix}_mlst.json"), path("version.txt"), emit: for_json
    script:
        """
        mkdir -p ${prefix}_mlst

        mlst \
            ${extra_params} \
            --json ${prefix}_mlst.json \
            --label ${prefix} \
            --threads ${task.cpus} \
            --nopath \
            "${assembly}" 2>&1 | tee ${prefix}_mlst.log

        mlst --version > version.txt

        # move files to result folder
        mv ${prefix}_mlst.json ${prefix}_mlst/
        mv ${prefix}_mlst.log ${prefix}_mlst/
        """
}

/* TODO, deprecate this in favour of json */
/* mlst_to_tsv: Add a TSV result to mlst folder

input:
    tuple: sample name, folder with mlst results
output:
    tuple: sample name, folder with mlst results
*/
process mlst_to_tsv {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input: 
        tuple val(prefix), path(mlst_path)
    output: 
        tuple val(prefix), path(mlst_path)
    script:
        """
        #!/usr/local/bin/Rscript

        mlst_fl <- "${mlst_path}/${prefix}_mlst.json"

        mlst_json <- jsonlite::read_json(mlst_fl)[[1]]

        if(length(mlst_json\$alleles) > 0 && !is.null(mlst_json\$alleles)) {
            dtx <- data.frame(gene = names(mlst_json\$alleles), 
                              allele = unlist(unname(mlst_json\$alleles)))
            dtx\$sequence_type  =mlst_json\$sequence_type
            dtx <- dtx[order(dtx[,"gene"]),]    

        } else {
            dtx <- data.frame(sequence_type = mlst_json\$sequence_type, gene="", allele="")
        }
        

        write.table(dtx, file='${mlst_path}/${prefix}_mlst.tsv', sep='\\t', quote=F, row.names=F)
        """
}


