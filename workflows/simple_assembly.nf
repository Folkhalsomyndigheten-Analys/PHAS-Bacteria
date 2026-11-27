/* simple_assembly: assembly of reads

input:
    tuple: sample id, path to reads
    str: sequencing platform
    str: medaka model
    str: extra parameters
output:
    tuple: sample id, path to assembly (.fasta)
    tuple: sample id, file for json
*/

include {spades} from "../modules/spades.nf"
include {flye} from "../modules/flye.nf"
include {medaka_polishing} from "../modules/medaka.nf"
include {unicycler_long_reads} from "../modules/unicycler.nf"
include {
    results2json as spades2json;
    results2json as flye2json; 
    results2json as medaka2json; 
    results2json as unicycler2json
} from "../modules/results2json.nf"

workflow simple_assembly {
    take:
        reads
        platform
        medaka_model
        extra_params
    main:
        if(platform ==~ /ion/ || platform ==~ /illumina/) {
            spades(reads, extra_params.spades)
            assembly = spades.out.assembly
            spades2json(spades.out.for_json, "spades")
            json = spades2json.out.json
        } else if(platform ==~ /nanopore/) {
            if (params.assembler_long_reads == "flye") {
                flye(reads, extra_params.flye)
                flye2json(flye.out.for_json, "flye")
                assembly_json = flye2json.out.json
                medaka_input = reads
                    .combine(flye.out.contigs, by: 0)
                    .combine(medaka_model)
            } else if (params.assembler_long_reads == "unicycler") {
                unicycler_long_reads(reads, extra_params.unicycler_long_reads)
                unicycler2json(unicycler_long_reads.out.for_json, "unicycler")
                assembly_json = unicycler2json.out.json
                medaka_input = reads
                    .combine(unicycler_long_reads.out.long_reads_assembly, by: 0)
                    .combine(medaka_model)
            } else {
                log.error("unsupported --assembler_long_reads. Chose one of ['flye', 'unicycler']")
                System.exit(1)
            }

            medaka_polishing(medaka_input, extra_params.medaka)
            medaka2json(medaka_polishing.out.for_json, "medaka")
            assembly = medaka_polishing.out.assembly
            json = medaka2json.out.json
                .join(assembly_json)
        }
    emit:
        assembly
        json
}
