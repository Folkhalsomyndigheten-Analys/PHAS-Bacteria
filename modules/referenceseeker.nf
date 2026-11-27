/* referenceseeker: rapid determination of appropriate reference genomes
homepage: https://github.com/oschwengers/referenceseeker

input:
    tuple: sample name, path to draft or finished genome (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to result (.tsv)
    tuple: sample name, file for json, version file
*/
process referenceseeker {
    container "quay.io/biocontainers/referenceseeker:1.8.0--pyhdfd78af_0"
    input:
        tuple val(prefix), path(genome)
        path(database)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_refseeker/"), emit: results
        tuple val(prefix), path("${prefix}_refseeker/${prefix}_refseeker.tsv"), path("version.txt"), emit: for_json
    script:
        """
        mkdir -p ${prefix}_refseeker
        referenceseeker \
            ${extra_params} \
            --threads ${task.cpus} \
            ${database} \
            ${genome} > ${prefix}_refseeker/${prefix}_refseeker.tsv

        referenceseeker -V > ${prefix}_refseeker/${prefix}_refseeker.version
        referenceseeker -V > version.txt
        """
}


/* extract taxid of best hit from referenceseeker results

input:
    tuple: sample name, path to referenceseeker results
output:
    tuple: sample name, taxid
*/
process extract_best_hit {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        tuple val(prefix), path(refseeker_results)
    output:
        tuple val(prefix), stdout, emit: taxid
    script:
        """
        #!/usr/bin/env Rscript
        library(tidyverse)
        results <- read_tsv(paste0("${refseeker_results}", "/${prefix}_refseeker.tsv"))

        # The results are ranked by the product of ANI and Con. DNA,
        # the first line then is the best match.
        taxid <- results[1,] %>%
            select(`Taxonomy ID`) %>%
            as.character()
            
        if(nrow(results) > 0) {
            cat(taxid)
        } else {
            cat("")
        }
        """
}

/* extract_best_hit_path: extract path to best reference genome from 
ReferenceSeeker database

input:
    tuple: sample name, ReferenceSeeker output (.tsv)
    str: path to ReferenceSeeker database
    str: path to an empty file (should not end with .fna or .fasta or their 
    gzipped versions)
output:
    tuple: sample name, path to best reference genome (from ReferenceSeeker 
    database, path/to/GCF_XXX.fna.gz)
*/
process extract_best_hit_path {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        tuple val(prefix), path(refseeker_results)
        val(db)
        val(empty_file)
    output:
        tuple val(prefix), stdout, emit: gcfid
    script:
        """
        #!/usr/bin/env Rscript
        library(tidyverse)
        results <- read_tsv("${refseeker_results}/${prefix}_refseeker.tsv")
        gcfid <- results %>%
            arrange(desc(ANI), desc(`Con. DNA`)) %>%
            slice(1) %>%
            pull(`#ID`)
        if(nrow(results) > 0) {
            cat(paste0("${db}/", gcfid, ".fna.gz"))
        } else {
            cat("${empty_file}")
        }
        """
}

/* return species from a taxid
This process uses taxadb: https://github.com/HadrienG/taxadb
input:
    tuple: sample name, taxid
    path: taxadb database
output:
    tuple: sample name, species
*/
process taxid_to_species {
    container "hadrieng/taxadb:0.12.1"
    input:
        tuple val(prefix), val(taxid)
        path(taxadb)
    output:
        tuple val(prefix), stdout, emit: species
    script:
        if( taxid != "" )
            """
            #!/usr/bin/env python
            from taxadb.taxid import TaxID
            taxid = TaxID(dbtype="sqlite", dbname="${taxadb}")
            lineage = taxid.lineage_name(${taxid}, ranks=True)
            for rank in lineage:
                if rank[0] == "species":
                    print(rank[1], end='')
            """
        else
            """
            echo -n "No species"
            """
}


/* return genus from a taxid
This process uses taxadb: https://github.com/HadrienG/taxadb
input:
    tuple: sample name, taxid
    path: taxadb database
output:
    tuple: sample name, genus
*/
process taxid_to_genus {
    container "hadrieng/taxadb:0.12.1"
    input:
        tuple val(prefix), val(taxid)
        path(taxadb)
    output:
        tuple val(prefix), stdout, emit: genus
    script:
        if( taxid != "" )
            """
            #!/usr/bin/env python
            from taxadb.taxid import TaxID
            taxid = TaxID(dbtype="sqlite", dbname="${taxadb}")
            lineage = taxid.lineage_name(${taxid}, ranks=True)
            for rank in lineage:
                if rank[0] == "genus":
                    print(rank[1], end='')
            """
        else
            """
            echo -n "No genus"
            """
}


/* referenceseeker_build_database: build refseeker database
homepage: https://github.com/oschwengers/referenceseeker

output:
    path: path to referenceseeker database
*/
process referenceseeker_build_database {
    container "quay.io/biocontainers/referenceseeker:1.8.0--pyhdfd78af_0"
    output:
        path("referenceseeker"), emit: db
    script:
        """
        mkdir -p referenceseeker && cd referenceseeker
        wget https://zenodo.org/record/4415843/files/bacteria-refseq.tar.gz
        tar -xzf bacteria-refseq.tar.gz
        rm bacteria-refseq.tar.gz
        """
}
