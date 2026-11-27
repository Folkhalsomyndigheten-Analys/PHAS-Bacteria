/* 
input: 
  channel with tuples: prefix, path to QC:ed reads
  channel with tuples: prefix, path to reference genome, get_species.out.reference
output:
  channel with tuples: 
*/

include {sort_and_index; faidx} from "../modules/samtools.nf"
include {bwa_index; bwa_align} from "../modules/bwa.nf"
include {bcftools_mpileup; bcftools_call} from "../modules/bcftools.nf"
include {vcf2tsv; results2json} from "../modules/results2json.nf"

workflow variant_calling {
    take:
        qc_reads
        reference
        extra_params
    main:
        // index the reference file (.fasta)
        // creating the reference channel as a value channel as it will be reused
        // for multiple samples
        ref_ch = Channel.value(file(reference))
        .map{ f -> tuple(f.simpleName, f) }
        bwa_index(ref_ch, extra_params.bwa_index)

        // align fastq reads with the reference 
        bwa_align(
            qc_reads.combine(bwa_index.out.index), 
            extra_params.bwa_align
        )

        sort_and_index(
            bwa_align.out.sam, 
            extra_params.samtools_sort,
            extra_params.samtools_index 
        )

        // bcftools variant calling
        faidx(
            ref_ch, 
            extra_params.faidx
        )
        bcftools_mpileup(
            sort_and_index.out.aln_idx, 
            faidx.out.index, 
            extra_params.bcftools_mpileup      
        )
        bcftools_call(
            bcftools_mpileup.out.mpileup, 
            extra_params.bcftools_call
        )
        
        // convert ot json
        vcf2tsv(bcftools_call.out.for_json)
        results2json(vcf2tsv.out.for_json, "variant_calling")

  emit:
    vcf = bcftools_call.out.calls
    json = results2json.out.json
}