/* subsampling: subsamples samples with more than an estimated 100x coverage

input:
    tuple: sample name, path to reads
    str: extra parameters
output:
    tuple: sample name, path to reads
    tuple: sample name, json files
*/

include {fastq_to_fasta} from "../modules/fastq_to_fasta.nf"
include {ntcard; get_subsampled_base_number} from "../modules/ntcard.nf"
include {rasusa} from "../modules/rasusa.nf"
include {
    results2json as ntcard2json; 
    results2json as rasusa2json
} from "../modules/results2json.nf"

workflow subsampling {
    take:
        reads
        extra_params
        subsample_cov
    main:
        fastq_to_fasta(reads)
        ntcard(fastq_to_fasta.out, 27, extra_params.ntcard)
        ntcard2json(ntcard.out.for_json, "ntcard")

        get_subsampled_base_number(ntcard.out.results, subsample_cov)
        rasusa(reads.join(get_subsampled_base_number.out.bases), extra_params.rasusa)
        rasusa2json(rasusa.out.for_json, "rasusa")
    emit: 
        reads = rasusa.out.results
        json = ntcard2json.out.json
            .join(rasusa2json.out.json)
}
