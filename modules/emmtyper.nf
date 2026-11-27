/* emmtyper: emm typing of Streptococcus pyogenes
homepage:
  https://github.com/MDU-PHL/emmtyper

input:
  tuple: sample prefix, path to assembly
  str: extra parameters
output:
  tuple: sample prefix, path to results (.tsv)
  tuple: sample name, file for json, version file
*/
process emmtyper {
    container "quay.io/biocontainers/emmtyper:0.1.0--py37_0"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_emmtyper.tsv"), emit: results
        tuple val(prefix), path("${prefix}_emmtyper.tsv"), path("version.txt"), emit: for_json
    script:
    if( species =~ /Streptococcus pyogenes/ )
        """
        # prep a file with headers
        emmtyper \
            ${extra_params} \
            -f verbose \
            -o "temp.tsv" \
            ${assembly}
        
        # since output does not create headers, create them manually and then add 
        # results
        echo "sample_name\tn_blast_hits\tn_clusters\temm_type\tposition\tpossible_emm_like_alleles\temm_like_positions_in_assembly\temm_cluster" > "${prefix}_emmtyper.tsv" 
        cat temp.tsv >>  "${prefix}_emmtyper.tsv"
        
        emmtyper --version > version.txt
        """
    else
        """
        echo "Sample is no Streptococcus pyogenes"
        touch "${prefix}_emmtyper.tsv"
        touch version.txt
        """
}
