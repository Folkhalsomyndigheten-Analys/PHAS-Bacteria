/* prefix_file: adds a prefix to a file
homepage: moduleHTML

input:
    path: path to file
output:
    path: path to prefixed file
*/
process prefix_file {
    input:
        val(prefix)
        tuple val(sample_id), path(file)
    output:
        tuple val(sample_id), path("${prefix}_${file}")
    script:
        """
        mv "${file}" "${prefix}_${file}"
        """
}
