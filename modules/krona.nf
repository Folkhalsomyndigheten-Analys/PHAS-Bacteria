/* kraken2_krona: Creates a krona plot from kraken2 report output
homepage: https://github.com/marbl/Krona/wiki

input:
    tuple: sample name, path to kraken2 report output
    str: path to taxonomy database
    str: extra parameters
output:
    tuple: sample name, path to krona output (.html)
    tuple: sample name, file for json, version file
*/
process kraken2_krona {
    container "quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1"
    input:
        tuple val(prefix), path(kraken2_report)
        path(krona_db)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_krona.html"), emit: report
        tuple val(prefix), path("${prefix}_krona.html"), path("version.txt"), emit: for_json
    script:
        """
        ktImportTaxonomy \
            ${extra_params} \
            -t 5 \
            -m 3 -i \
            -tax ${krona_db} \
            -o ${prefix}_krona.html \
            ${kraken2_report}

        ktImportTaxonomy | grep KronaTools | awk '{print \$3}' > version.txt
        """
}

/* krona_build_database: Build the Krona taxonomy db
homepage: https://github.com/marbl/Krona/wiki

output:
    str: path to Krona taxonomy database 
*/
process krona_build_database {
    container "quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1"
    output:
        path("krona"), emit: krona_db
    script:
        """
        mkdir -p krona
        ktUpdateTaxonomy.sh krona
        """
}

/* krona and kronatools: Krona creates interactive HTML5 charts of hierarchical data
homepage: //https://github.com/marbl/Krona
*/

/* ktImportText: create a chart based on a text file that lists values and wedge hierarchies to add them to
input:
    tuple: sample name, tab-delimited text file
    str: extra parameters
output:
	tuple: sample name, html file containing an interactive krona plot
    tuple: sample name, file for json, version file

*/
process krona_ktImportText {
    container "quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1"
    input:
        tuple val(prefix), path(txt)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_krona.html"), emit: report
        tuple val(prefix), path("${prefix}_krona.html"), path("version.txt"), emit: for_json
    script:
        """
        ktImportText \
            ${extra_params} \
            $txt -o ${prefix}_krona.html

        ktImportTaxonomy | grep KronaTools | awk '{print \$3}' > version.txt
        """
}



