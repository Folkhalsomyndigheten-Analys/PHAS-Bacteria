/* ntcard: Estimate k-mer coverage
homepage: https://github.com/bcgsc/ntCard

input:
    tuple: sample name, path to reads file
    int: k-mer length (comma separated vector of integers)
    str: extra parameters
output:
    tuple: sample name,
    tuple: sample name, file for json, version file
*/
process ntcard {
    container "quay.io/biocontainers/ntcard:1.2.2--he513fc3_0"
    input:
        tuple val(prefix), path(reads)
        val(kmer_size)
        val(extra_params)
    output:
        tuple val(prefix), stdout, emit: "stdout"
        tuple val(prefix), path("${prefix}_kmer_cov.txt"), emit: "results"
        tuple val(prefix), path("${prefix}_ntcard.json"), path("version.txt"), emit: for_json
    script:
        """
        ntcard \
            ${extra_params} \
            -t ${task.cpus} \
            --kmer ${kmer_size} \
            --cov 5000 \
            -p ${prefix} \
            -o ${prefix}_kmer_cov.txt \
            ${reads} > "${prefix}_kmer_summary.txt"

            touch "${prefix}_ntcard.json"

            ntcard --version 2>&1 | head -n 1 > version.txt
        """
}

/* get_subsampled_base_number: estimates amount of bases for subsampling from 
kmer frequencies
homepage: moduleHTML

input:
    tuple: sample name, path to kmer frequency file (ntcard output)
    int: approximate target coverage
output:
    tuple: sample name, genome size (integer)
*/
process get_subsampled_base_number {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"

    input:
        tuple val(prefix), path(kmer_freq)
        val(target_coverage)
    output:
        tuple val(prefix), stdout, emit: bases
        tuple val(prefix), path("${prefix}_subsampling_est*.{png,json}"), emit: results
    script:
        """
        #!/usr/local/bin/Rscript
        library(tidyverse)
        
        # prepare the data & calculate total bases
        kmer_data <- "${kmer_freq}" %>%
            read_delim() %>% 
            arrange(f) %>% 
            mutate(
                qrt = 0, 
                nxf = n*f 
            )
        n_bases_100x = kmer_data %>%
            filter(f > 100) %>%
            pull(nxf) %>%
            sum()
        
        if(n_bases_100x > 5e8) {
            # find frequency with most kmers (percentage wise) above f = 100
            kmer_data[100:nrow(kmer_data), "qrt"] <- 
                cumsum(kmer_data\$n[100:nrow(kmer_data)])/sum(kmer_data\$n[100:nrow(kmer_data)])
            f_max <- which(kmer_data\$qrt > 0.99 )[1]
            
            # smooth n
            wnd <- as.integer(f_max/50)
            n_smooth <- ksmooth(
                x = kmer_data\$f,
                y = kmer_data\$n,
                kernel = "box", 
                bandwidth = wnd
            )\$y
            kmer_data\$n_smooth <- n_smooth
            
            # find valley and peak
            f_min <- quantmod::findValleys(n_smooth,5)[1]
            f_peak <- kmer_data %>% 
                filter(f >= f_min & f <= f_max) %>% 
                filter(n_smooth == max(n_smooth)) %>% 
                filter(n == max(n)) %>% 
                pull(f) 
            n_max <- kmer_data %>% 
                filter(f == f_peak) %>% 
                pull(n)
                
            # plot
            mytheme <- theme(
                panel.background = element_blank()
            )
            p1 =   ggplot(kmer_data) + 
                geom_line(aes(x=f,y=n)) + 
                ggtitle("${prefix}") +
                geom_line(aes(x=f,y=n_smooth),col='red',lwd=3,alpha=0.4) +
                geom_vline(aes(xintercept = f_min), col="darkblue", linetype = "dashed") +
                geom_vline(aes(xintercept = f_max), col="darkblue", linetype = "dashed") +
                geom_vline(aes(xintercept = f_peak), col="green")+
                coord_cartesian(xlim=c(0, f_peak*4), ylim=c(0,n_max*1.2)) +
                mytheme
            ggsave(p1, filename = "${prefix}_subsampling_est_plot1.png", width = 8, height = 8)
            p2 = ggplot(kmer_data) + 
                geom_point(aes(x=f,y=n))   + 
                ggtitle("${prefix}") + 
                scale_y_log10() +
                geom_vline(aes(xintercept = f_min), col="darkblue", linetype = "dashed") +
                geom_vline(aes(xintercept = f_max), col="darkblue", linetype = "dashed") +
                mytheme
            ggsave(p2, filename = "${prefix}_subsampling_est_plot2.png", width = 8, height = 8)
  
            # calculate scaling factor
            scaling_factor <- ${target_coverage}/f_peak

            # approximate number of bases to keep
            options(scipen=999)
            new_bases <- signif((n_bases_100x*scaling_factor), digits = 3)

            # summarize results
            results <- list(
                n_bases_100x = n_bases_100x, 
                f_min = f_min,
                f_peak = f_peak, 
                scaling_factor = scaling_factor, 
                n_subsampled_bases = new_bases
            )

        } else {
            scaling_factor <- 1
            results <- list(
                n_bases_100x = n_bases_100x, 
                f_min = NA,
                f_peak = NA, 
                scaling_factor = NA, 
                n_subsampled_bases = NA
            )
        }
        if(scaling_factor < 1) {
            cat(new_bases) 
        } else {
            cat(0)
        }
        results_json <- jsonlite::toJSON(results, auto_unbox = TRUE)
        writeLines(results_json, "${prefix}_subsampling_est.json")
        """
}

