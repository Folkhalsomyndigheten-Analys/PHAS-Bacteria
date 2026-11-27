/* report: renders an Rmarkdown report to html summarizing pipeline results
homepage: moduleHTML

input:
    str: path to Rmd template (.Rmd)
    str: path to stylesheet (.css)
    tuple: sample name, paths to:
             results_json output (.json file)
             kraken2_krona output (.html file)
output:
    tuple: sample name, path to report file (.html)
*/
process report {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        path(template)
        path(css)
        tuple val(prefix), path(results_json), path(krona_output)
    output:
        tuple val(prefix), path("${prefix}_report.html")
    script:
        """
        #!/usr/local/bin/Rscript
        file.copy("${template}", paste0(getwd(), "/template.Rmd"))
        file.copy("${css}", paste0(getwd(), "/styles.css"))
        dir.create("www")
        file.copy("${krona_output}", paste0(getwd(), "/www/krona.html"))
        rmarkdown::render( 
            input = "template.Rmd", 
            envir = new.env(),
            params = list(
                results_json = "${results_json}"
            ),
            knit_root_dir = getwd(),
            output_dir = getwd(),
            output_file = "${prefix}_report.html"
        )
        """
}
