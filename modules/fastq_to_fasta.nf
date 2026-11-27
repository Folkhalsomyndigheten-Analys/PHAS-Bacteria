/* fastq_to_fasta: converts fastq(.gz) to fasta

input:
    tuple: sample name, path to reads (.fastq or .fastq.gz)
output:
    tuple: sample name, path to reads (.fasta)
*/
process fastq_to_fasta {
    container "ubuntu:22.04"
    input:
        tuple val(prefix), path(reads)
    output:
        tuple val(prefix), path("${prefix}*.fasta")
    script:
        def paired_end = "${reads instanceof List}".toBoolean()
        // zcat -f transparently handles both gzipped and plain fastq
        if(paired_end) {
            """
            zcat -f "${reads[0]}" | sed -n '1~4s/^@/>/p;2~4p' > "${prefix}_1.fasta"
            zcat -f "${reads[1]}" | sed -n '1~4s/^@/>/p;2~4p' > "${prefix}_2.fasta"
            """
        } else {
            """
            zcat -f "${reads}" | sed -n '1~4s/^@/>/p;2~4p' > "${prefix}.fasta"
            """
        } 
}
