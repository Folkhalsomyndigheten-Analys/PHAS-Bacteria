/* result_json: creates a summary of results in json  format

input:
    tuple: sample name, paths to:
             QUAST output
             BUSCO output
             Species (OBS! not a path but a value)
             ReferenceSeeker output
             AMRFinderPlus output
             Bakta output
             MLSTcheck output
             Platon output
             SQS output
             LQS output
             Kraken 2 contamination output
             ECtype output
             Seqsero2 output
    str: sample ID
    str: sample name
output:
    tuple: sample name, path to json summary file
*/
process result_json {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        tuple val(prefix),  path(quast_output), path(busco_output), val(species), path(referenceseeker_output), 
                            path(amrfinder_output), path(bakta_output), path(mlst_output), path(platon_output), val(sqs), val(lqs), 
                            path(contamination_output), path(e_coli_ectyper_output), path(salmonella_seqsero2_output),
                            path(staphylococcus_spatyper_output), path(staphylococcus_sccmec_output), path(legionella_legsta_output), path(mykrobe_output) 
        val(sample_id) 
        val(sample_name)
        val(pipeline_name)
        val(pipeline_version)
    output:
        tuple val(prefix), path("${prefix}_results.json")
    script:
        """
        #!/usr/local/bin/Rscript
        library(tidyverse)

        # Auxiliary function
        validate_expression <- function(EXPR){
            res <- tryCatch({EXPR},
            error=function(cond) {
            return (NULL)
            }  )
            return (res)
        }
        # input ----------------------------------------------------------------
        input <- list(
            contamination = list(
                res = "${contamination_output}/${prefix}_kraken2_report", 
                log = "${contamination_output}/${prefix}_kraken2.log", 
                version = "${contamination_output}/${prefix}_kraken2.version"
            ),
            refseeker = list(
                res = "${referenceseeker_output}/${prefix}_refseeker.tsv", 
                log = "${referenceseeker_output}/${prefix}_refseeker.version"
            ),
            quast = list(
                res = "${quast_output}/transposed_report.tsv",
                log = "${quast_output}/quast.log"
            ),
            busco = list(
                res = "${busco_output}/short_summary.specific.bacteria_odb10.${prefix}_busco.txt", 
                log = "${busco_output}/logs/busco.log"
            ),
            amrfinder = list(
                res = "${amrfinder_output}/${prefix}_amr.tsv", 
                log = "${amrfinder_output}/${prefix}_amr.log"
            ), 
            bakta = list(
                res = "${bakta_output}/${prefix}_bakta.json", 
                log = "${bakta_output}/${prefix}_bakta.log"
            ), 
            mlst = list(
                res = "${mlst_output}/${prefix}_mlst.json", 
                log = "${mlst_output}/${prefix}_mlst.log", 
                version = "${mlst_output}/${prefix}_mlst.version"
            ), 
            platon = list(
                res = "${platon_output}/${prefix}_platon.json", 
                log = "${platon_output}/${prefix}_platon.log"
            ),
            e_coli_ectyper = list(
                res = "${e_coli_ectyper_output}/${prefix}.tsv", 
                log = "${e_coli_ectyper_output}/${prefix}_ectyper.log"
            ),
            salmonella_seqsero2 = list(
                res = "${salmonella_seqsero2_output}/SeqSero_result.tsv",
                log = "${salmonella_seqsero2_output}/SeqSero_log.txt",
                version = "${salmonella_seqsero2_output}/SeqSero_version.txt"
            ),
            staphylococcus_spatype = list(
                res = "${staphylococcus_spatyper_output}/${prefix}.tsv", 
                log = "${staphylococcus_spatyper_output}/${prefix}_spatyper.log"
            ),
            staphylococcus_sccmec = list(
                res = "${staphylococcus_sccmec_output}/${prefix}.tsv", 
                log = "${staphylococcus_sccmec_output}/${prefix}_sccmec.log"
            ),
            legionella_legsta = list(
                res = "${legionella_legsta_output}/${prefix}_legsta.tsv", 
                log = "${legionella_legsta_output}/${prefix}_legsta.log"
            ),
            mykrobe = list(
                res = "${mykrobe_output}/${prefix}_mykrobe.csv", 
                log = "${mykrobe_output}/${prefix}_mykrobe.log"
            )
        )
        print(input)

        # results --------------------------------------------------------------
        results <- list(
            Sample_Name = "${sample_name}", 
            Sample_ID = "${sample_id}",
            Target = "${species}", 
            Pipeline = "${pipeline_name}",
            Pipeline_Version = "${pipeline_version}",
            Primary_Result = NA, 
            Secondary_Result = NA, 
            QC = list(
                Sequencing_Quality_Score = NA, 
                Library_Quality_Score = NA, 
                Auto_Approval = NA
            ), 
            Additional_Results = list()
        )

        if(results\$Sample_Name == "")
            results\$Sample_Name <- "${prefix}"

        if(results\$Sample_ID == "")
            results\$Sample_ID <- "${prefix}"
        res_list <- list(
            data = NA, 
            log = NA, 
            version = NA
        )

        # contamination --------------------------------------------------------
        contamination <- res_list

        contamination\$data <- validate_expression(
            readr::read_delim(
                input\$contamination\$res, 
                delim = "\t"
            )
        )
        contamination\$log <- validate_expression(readLines(input\$contamination\$log))
        contamination\$version <- validate_expression(
            readLines(input\$contamination\$version) %>%
                .[grepl("version", .)] %>%
                stringr::str_remove("Kraken version ")
        ) 

        # referenceseeker ------------------------------------------------------
        refseeker <- res_list
        
        refseeker\$data <- readr::read_delim(
            input\$refseeker\$res, 
            delim = "\t"
        )
        refseeker\$log <- readLines(input\$refseeker\$log)
        refseeker\$version <- refseeker\$log %>% 
            stringr::str_extract("[:digit:].[:digit:].[:digit:]")
        print(refseeker\$version)

        # bakta ----------------------------------------------------------------
        bakta <- res_list
        bakta\$data <- validate_expression(
            jsonlite::fromJSON(
            input\$bakta\$res, 
            simplifyDataFrame = TRUE
            )
        )
        bakta\$log <- validate_expression(readLines(input\$bakta\$log))
        bakta\$version <- validate_expression(
            bakta\$data\$version\$bakta
            )
        bakta\$db_version <- validate_expression(
            bakta\$data\$version\$db
        )
        # quast ----------------------------------------------------------------
        quast <- res_list
        quast\$data <- readr::read_delim(file = input\$quast\$res, delim = "\\t") %>% 
            janitor::clean_names()
        quast\$log <- readLines(input\$quast\$log)
        quast\$version <- quast\$log %>% 
            .[grepl("Version:", .)] %>%
            stringr::str_extract("[:digit:].[:digit:].[:digit:]")
        quast\$contigs <- tibble(
            feature = colnames(quast\$data), 
            value = quast\$data[1, ] %>% as.character()
        ) %>% 
            filter(grepl("number_contigs_|total_length_", feature)) %>% 
            mutate(
                type = case_when(
                    grepl("total_length", feature) ~ "total_length", 
                    grepl("number_contigs", feature) ~ "number_contigs"
                ), 
                contig_size = case_when(
                    grepl("_0_", feature) ~ "&ge; 0 bp", 
                    grepl("_1000_", feature) ~ "&ge; 1 000 bp", 
                    grepl("_5000_", feature) ~ "&ge; 5 000 bp", 
                    grepl("_10000_", feature) ~ "&ge; 10 000 bp", 
                    grepl("_25000_", feature) ~ "&ge; 25 000 bp", 
                    grepl("_50000_", feature) ~ "&ge; 50 000 bp"
                ), 
                contig_size_kbp = case_when(
                    grepl("_0_", feature) ~ 0, 
                    grepl("_1000_", feature) ~ 1, 
                    grepl("_5000_", feature) ~ 5, 
                    grepl("_10000_", feature) ~ 10, 
                    grepl("_25000_", feature) ~ 25, 
                    grepl("_50000_", feature) ~ 50
                )
            ) %>% 
            select(value, type, contig_size, contig_size_kbp)

        # busco ----------------------------------------------------------------
        busco <- res_list
        busco\$raw <- readLines(input\$busco\$res)
        busco\$data <- busco\$raw %>% 
            .[grepl("C:", .)] %>% 
            gsub("\\t| |\\\\]", "", .) %>% 
            str_split("\\t|,|\\\\[") %>% 
            unlist() %>% 
            as_tibble() %>% 
            separate(
                value,
                into = c("code", "percentage"),
                sep = ":"
            ) %>% 
            filter(!code %in% c("n", "C")) %>% 
            mutate(
                percentage_n = as.numeric(gsub("%", "", percentage))
            )
        busco\$log <- readLines(input\$busco\$log)
        busco\$version <- busco\$raw[1] %>% 
            gsub("# BUSCO version is: ", "", .)

        # mlst_check -----------------------------------------------------------
        mlst <- res_list
        mlst_json <- validate_expression(
            jsonlite::read_json(input\$mlst\$res)[[1]])

        dtx <- data.frame(isolate=mlst_json\$filename, sequence_type=mlst_json\$sequence_type)

        if(length(mlst_json\$alleles) > 0 && !is.null(mlst_json\$alleles)) {
            for( allele in names(mlst_json\$alleles)) {
                dtx[[allele]] <- mlst_json\$alleles[[allele]]
            }
        }


        mlst\$data <- dtx

        mlst\$log <- validate_expression(readLines(input\$mlst\$log))
        mlst\$version <- validate_expression(
            readLines(input\$mlst\$version) %>% 
                 stringr::str_remove("mlst ")
            )

        # amrfinder ------------------------------------------------------------
        amrfinder <- res_list
        amrfinder\$data <- validate_expression(
            readr::read_delim(
            file = input\$amrfinder\$res, 
            delim = '\\t'
            ) %>%
                select(
                    Class, 
                    'Gene symbol',
                    Similarity = '% Identity to reference sequence', 
                    Length = 'Target length',
                    'CDS covered' = '% Coverage of reference sequence', 
                    Method, 
                    'Contig id'
                ) %>% 
                arrange(Class)
            )
        amrfinder\$log <- validate_expression(readLines(input\$amrfinder\$log))
        amrfinder\$version <- validate_expression(
            amrfinder\$log %>% 
            .[grepl('Software version:', .)] %>% 
            gsub('Software version: ', '', .)
            )

        ### platon ---------------------------------------------------------------
        platon <- res_list
        if(file.exists(input\$platon\$res)) { # read if file exists
            platon_json <- validate_expression(
                jsonlite::fromJSON(txt = input\$platon\$res, 
                                    simplifyDataFrame = TRUE)
                )
            if(length(platon_json) > 0) { # create result if non-empty
                plasmids <- tibble()
                for(contig in names(platon_json)) {
                    if(is.data.frame(platon_json[[contig]][["plasmid_hits"]])!=0) {
                        contig_df <- platon_json[[contig]][["plasmid_hits"]] %>% 
                            tibble() %>% 
                            mutate(contig_id = stringr::str_extract(contig, "NODE_[:digit:]+")) 
                        plasmids <- plasmids %>% 
                            bind_rows(contig_df)
                        plasmids\$plasmid_id <- plasmids\$plasmid\$id
                        plasmids\$plasmid_length <- plasmids\$plasmid\$length
                        plasmids <- plasmids %>% 
                            select(
                                contig_id, start = contig_start, end = contig_end, plasmid_start, plasmid_end, plasmid_id, plasmid_length, coverage, identity
                            )
                    }
                }
            } else {
                plasmids <- tribble(
                ~'contig_id', ~'start', ~'end', ~'plasmid_start', ~'plasmid_end', ~'plasmid_id', ~'plasmid_length', ~'coverage', ~'identity'
                ) 
            }
        } else {
            plasmids <- tribble(
            ~'contig_id', ~'start', ~'end', ~'plasmid_start', ~'plasmid_end', ~'plasmid_id', ~'plasmid_length', ~'coverage', ~'identity'
            ) 
        }
        platon\$data <- plasmids
        platon\$log <- validate_expression(readLines(input\$platon\$log))
        platon\$version <- validate_expression(
                platon\$log[1] %>% 
                str_split(pattern = ' ') %>% 
                unlist() %>% 
                tail(1)
            )

        # e_coli_ectyper ---------------------------------------------------------------
        e_coli_ectyper <- res_list

        e_coli_ectyper\$data <- validate_expression(readr::read_delim(
            input\$e_coli_ectyper\$res, 
            delim = "\\t"
        ))
        e_coli_ectyper\$data[is.na(e_coli_ectyper\$data)] <- "-"
        e_coli_ectyper\$log <- validate_expression(readLines(input\$e_coli_ectyper\$log))
        e_coli_ectyper\$version <- validate_expression(e_coli_ectyper\$log[grepl("Starting ectyper", e_coli_ectyper\$log)] %>%
            stringr::str_extract("[:digit:][:punct:][:digit:][:punct:][:digit:]"))
        e_coli_ectyper\$db_version <- validate_expression(e_coli_ectyper\$data\$Database)

        # salmonella seqsero2
        salmonella_seqsero2 <- res_list
        salmonella_seqsero2\$data <- validate_expression(readr::read_delim(file = input\$salmonella_seqsero2\$res, delim = "\\t"))
        salmonella_seqsero2\$log <- validate_expression(readLines(input\$salmonella_seqsero2\$log))
        salmonella_seqsero2\$version <- validate_expression(readLines(input\$salmonella_seqsero2\$version))

        # staphylococcus spatype
        staphylococcus_spatype <- res_list
        staphylococcus_spatype\$data <- validate_expression(readr::read_delim(file = input\$staphylococcus_spatype\$res, delim = "\\t"))
        staphylococcus_spatype\$log <- validate_expression(readLines(input\$staphylococcus_spatype\$log))

        # staphylococcus_sccmec
        staphylococcus_sccmec <- res_list
        staphylococcus_sccmec\$data <- validate_expression(readr::read_delim(file = input\$staphylococcus_sccmec\$res, delim = "\\t"))
        staphylococcus_sccmec\$log <- validate_expression(readLines(input\$staphylococcus_sccmec\$log))

        # legionella_legsta
        legionella_legsta <- res_list
        legionella_legsta\$data <- validate_expression(readr::read_delim(file = input\$legionella_legsta\$res, delim = "\\t"))
        legionella_legsta\$log <- validate_expression(readLines(input\$legionella_legsta\$log))

        # mykrobe
        mykrobe <- res_list
        mykrobe\$data <- validate_expression(readr::read_delim(file = input\$mykrobe\$res, delim = ","))
        mykrobe\$log <- validate_expression(readLines(input\$mykrobe\$log))
        
        # result summary -------------------------------------------------------
        ## primary result ----
        if(!is.null(mlst\$data) && nrow(mlst\$data) > 0) {
            results\$Primary_Result <- as.character(mlst\$data[, "sequence_type"]) # sequencing type
        }

        ## secondary result ----
        if(!is.null(amrfinder\$data) && nrow(amrfinder\$data > 0)) {
            results\$Secondary_Result <- paste(unique(pull(amrfinder\$data, Class)), collapse = ',') # antimicrobial resistance
        } else {
           results\$Secondary_Result <- "Not available" 
        }

        ## qc ----
        #if(!is.null(quast\$data) && nrow(quast\$data) > 0) {
            #results\$QC\$Sequencing_Quality_Score <- quast\$data\$mapped_percent # percent mapped reads
        #}

        sqs_value <- as.numeric(readLines("${sqs}", n = 1))
        lqs_value <- as.numeric(readLines("${lqs}", n = 1))
        if (is.nan(sqs_value) || is.null(sqs_value) || is.na(sqs_value)){ sqs_value <- 0 }
        if (is.nan(lqs_value) || is.null(lqs_value) || is.na(lqs_value)){ lqs_value <- 0 }

        results\$QC\$Sequencing_Quality_Score <- sqs_value # percent mapped reads
        results\$QC\$Library_Quality_Score <- lqs_value # percent coverage

        #results\$QC\$Sequencing_Quality_Score <- as.numeric(readLines("${sqs}", n = 1)) # percent mapped reads
        #results\$QC\$Library_Quality_Score <- as.numeric(readLines("${lqs}", n = 1)) # percent coverage
        results\$QC\$Annotation_Quality_Score <- 100 #TODO
        results\$QC\$Auto_Approval <- NA

        ## additional results ----
        results\$Additional_Results\$contamination <- contamination
        results\$Additional_Results\$refseeker <- refseeker
        results\$Additional_Results\$bakta <- bakta
        results\$Additional_Results\$quast <- quast
        results\$Additional_Results\$busco <- busco
        results\$Additional_Results\$mlst_check <- mlst
        results\$Additional_Results\$amrfinder <- amrfinder
        results\$Additional_Results\$platon <- platon
        results\$Additional_Results\$e_coli_ectyper <- e_coli_ectyper
        results\$Additional_Results\$salmonella_seqsero2 <- salmonella_seqsero2
        results\$Additional_Results\$staphylococcus_spatype <- staphylococcus_spatype
        results\$Additional_Results\$staphylococcus_sccmec <- staphylococcus_sccmec
        results\$Additional_Results\$legionella_legsta <- legionella_legsta
        results\$Additional_Results\$mykrobe <- mykrobe

        ## convert to json ----
        results_json <- jsonlite::toJSON(results, auto_unbox = TRUE, pretty = TRUE)
        writeLines(results_json, "${prefix}_results.json")
        """
}
