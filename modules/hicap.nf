/* hicap: Identify cap locus serotype and structure in your Haemophilus influenzae assemblies.
homepage:
  https://github.com/scwatts/hicap

input:
  tuple: sample prefix, path to assembly
  str: extra parameters
output:
  tuple: sample prefix, paths to hicap result files (.gbk, .svg, .tsv)
  tuple: sample name, file for json, version file
*/
process hicap {
    container "quay.io/biocontainers/hicap:1.0.4--pyhdfd78af_1"
    input:
        tuple val(prefix), path(assembly), val(species)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_hicap.*"), emit: results
        tuple val(prefix), path("${prefix}_hicap.tsv"), path("version.txt"), emit: for_json
    script:
    if( species =~ /Haemophilus influenzae/ )
        """
        mkdir results
        hicap \
            ${extra_params} \
            -q ${assembly} \
            -o "results"
        
        if [ ! -f results/*.tsv ]; then
            echo "No results"
            touch ${prefix}_hicap.tsv
            touch ${prefix}_hicap.gbk
            touch ${prefix}_hicap.svg
        else 
            mv results/*.tsv ${prefix}_hicap.tsv
            mv results/*.gbk ${prefix}_hicap.gbk
            mv results/*.svg ${prefix}_hicap.svg
        fi

        cp .command.log ${prefix}_hicap.log
        hicap --version > version.txt
        """
    else
        """
        echo "Sample is no Haemophilus influenzae"
        touch ${prefix}_hicap.tsv
        touch ${prefix}_hicap.gbk
        touch ${prefix}_hicap.svg
        touch version.txt
        """   
}

