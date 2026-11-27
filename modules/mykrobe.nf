/* mykrobe: Antibiotic resistance prediction for Mycobacterium tuberculosis, 
            Staphylococcus aureus, Shigella sonnei, Salmonella typhi
homepage: https://https://github.com/Mykrobe-tools/mykrobe

input:
    tuple: sample name, reads in fastq(.gz) format, organism
    str: coverage cutoff for typing
    str: extra parameters
output:
    tuple: sample name, output in tsv format
    tuple: sample name, file for json, version file
*/
process mykrobe {
    container "quay.io/biocontainers/mykrobe:0.13.0--py310hda10691_0"
    input:
        tuple val(prefix), path(reads), val(species)
        val(typing_coverage_cutoff)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_mykrobe/"), emit: results
        tuple val(prefix), path("${prefix}_mykrobe/${prefix}_mykrobe.csv"), path("version.txt"), emit: for_json
    script:
        def mem = "${task.memory.toString().replaceAll(/[\sGB]/,'')}"
        mem = Integer.parseInt(mem)
        mem = Math.round(mem * 0.9 )
        if( species =~ /Mycobacterium tuberculosis/ )
            """
            mkdir "${prefix}_mykrobe"
            mykrobe predict \
                ${extra_params} \
                -t ${task.cpus} \
                -m "${mem}GB" \
                --guess_sequence_method \
                --species tb \
                --format csv \
                --min_gene_percent_covg_threshold "${typing_coverage_cutoff}" \
                --sample "${prefix}" \
                -o "${prefix}_mykrobe/${prefix}_mykrobe.csv" \
                -i ${reads}
            mykrobe --version >> version.txt
            
            cp .command.log "${prefix}_mykrobe/${prefix}_mykrobe.log"
            """         
        else
            """
            echo "Sample is no Mycobacterium tuberculosis"
            mkdir "${prefix}_mykrobe"
            touch "${prefix}_mykrobe/${prefix}_mykrobe.csv"
            touch "version.txt"
            """                                   
}
