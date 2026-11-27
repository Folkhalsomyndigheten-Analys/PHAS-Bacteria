/* amrfinder: finds antimicrobial resistance
homepage: https://github.com/ncbi/amr/wiki

input:
    tuple: sample name, assembly in fasta format, amrfinder database, organism
    str: extra parameters
output:
    tuple: sample name, path to amrfinder output directory
    tuple: sample name, file for json, version file
*/
process amrfinder {
    container "quay.io/biocontainers/ncbi-amrfinderplus:3.12.8--h283d18e_0"
    input:
        tuple val(prefix), path(assembly), path(database), val(organism)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_amr/"), emit: results
        tuple val(prefix), path("${prefix}_amr/${prefix}_amr.tsv"), path("version.txt"), emit: for_json
    script:
        def organism_input = "${organism}" == "No organism" ? "" : "--organism \"${organism}\""
        """
        mkdir -p ${prefix}_amr
        amrfinder \
            ${extra_params} \
            --threads ${task.cpus} \
            --plus \
            --name ${prefix} \
            --database ${database} \
            --nucleotide ${assembly} \
            ${organism_input} \
            --mutation_all ${prefix}_amr/${prefix}_all_mutations.tsv \
            -o ${prefix}_amr/${prefix}_amr.tsv
        
        cp .command.log ${prefix}_amr/${prefix}_amr.log
        amrfinder --version >> version.txt
        """                                 
}

/* get_amrfinder_organisms: gets the organisms in the supplied database
homepage: https://github.com/ncbi/amr/wiki

input:
    str: path to AMRFinderPlus database
output:
    str: path to file with listed organisms 
*/
process get_amrfinder_organisms {
    container "quay.io/biocontainers/ncbi-amrfinderplus:3.12.8--h283d18e_0"
    input:
        path(database)
    output:
        path("amrfinder_organisms.txt")
    script:
        """
        amrfinder -l --database ${database} > amrfinder_organisms.txt
        """
}

/* refseeker_to_amrfinder: converts species from referenceseeker to amrfinder
organism
homepage: https://github.com/ncbi/amr/wiki

input:
    tuple: sample name, species from referenceSeeker
    str: path to amrfinderplus file with listed organisms (get_amrfinder_organisms
    output)
output:
    tuple: sample name, amrfinder organism
*/
process refseeker_to_amrfinder {
    container "rocker/tidyverse:4.2.0"
    input:
        tuple val(prefix), val(species)
        path(amrfinder_organisms)
    output:
        tuple val(prefix), stdout, emit: organism
    script:
        """
        #!/usr/bin/env Rscript
        library(tidyverse)

        amr_org <- readLines("${amrfinder_organisms}") %>% 
            .[str_detect(., "Available --organism options: ")] %>% 
            str_remove("Available --organism options: ") %>% 
            str_split(", ") %>% 
            unlist() %>% 
            str_replace("_", " ")

        amr_match <- amr_org %>% 
            lapply(function(x) str_detect("${species}", x)) %>% 
            unlist() 

        if(any(amr_match)) {
            cat(amr_org[amr_match])
        } else {
            cat("No organism")
        }
        """
}

/* amrfinder_build_database: build amrfinder database
homepage: https://github.com/ncbi/amr/wiki

output:
    path: path to amrfinder database
*/
process amrfinder_build_database {
    container "quay.io/biocontainers/ncbi-amrfinderplus:3.12.8--h283d18e_0"
    output:
        path("amrfinder"), emit: amrfinder_db
    script:
        """
        mkdir -p amrfinder
        amrfinder_update --threads "${task.cpus}" -d amrfinder
        """
}

