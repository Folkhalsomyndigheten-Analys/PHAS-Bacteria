/* tbprofiler Profiling tool for Mtb to detect resistance and strain type from WGS data
homepage: https://github.com/jodyphelan/TBProfiler

input:
    tuple: sample name, read files 
    path: path to the tb-profiler database
    str: platform
    str: extra parameters
output:
    tuple: sample name, json output from tbprofiler
    tuple: sample name, json output,  version file
*/
process tbprofiler {
    container "quay.io/biocontainers/tb-profiler:5.0.1--pyhdfd78af_1"
    input:
        tuple val(prefix), path(reads), val(species)
        path(database)
        val(platform)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_tbprofiler/${prefix}.results.json"), emit: results
        tuple val(prefix), path("${prefix}_tbprofiler/${prefix}.results.json"), path("version.txt"), emit: for_json
    script:
        def paired_end = "${reads instanceof List}".toBoolean()
        def input_reads = paired_end ? "-1 \"${reads[0]}\" -2 \"${reads[1]}\"" : "-1 \"${reads}\""
        def opt_platform = platform == "nanopore" ? "--platform nanopore" : ""
        if( species =~ /Mycobacterium tuberculosis/ )     
            """
            tb-profiler profile \
                ${extra_params} \
                $input_reads \
                $opt_platform \
                -p "${prefix}" \
                -t ${task.cpus} \
                --dir "${prefix}_tbprofiler" \
                --external_db "${database}/tbdb"
            tb-profiler version > version.txt

            # it creates a results folder, we move the file one level up
            mv "${prefix}_tbprofiler/results/${prefix}.results.json" "${prefix}_tbprofiler/${prefix}.results.json"
            """
        else
            """
            echo "Sample is not Mycobacterium tuberculosis"
            mkdir "${prefix}_tbprofiler"
            touch "${prefix}_tbprofiler/${prefix}.results.json"
            touch "version.txt"
            """    
                            
}


process tbprofiler_build_database {
    container "quay.io/biocontainers/tb-profiler:5.0.1--pyhdfd78af_1"
    input:
        path(ref)
        path(mutations)
    output:
        path("tbdb/"), emit: tbprofiler_db
    script:        
        """
        git clone https://github.com/jodyphelan/tbdb.git
        cd tbdb
        tb-profiler create_db --csv "${mutations}" --match_ref "${ref}"
        """                                 
}

