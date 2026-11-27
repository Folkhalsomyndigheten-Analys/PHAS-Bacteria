/* assembly_qc: assembly quality control

input:
    path: path to reads
    path: to assembly
    path: to reference
    path: to busco db
    str: busco lineage
    str: sequencing platform 
    str: extra parameters
output:
    tuple: sample name, qc results
    tuple: sample name, json files
*/

include {quast} from "../modules/quast.nf"
include {busco} from "../modules/busco.nf"
include {
    results2json as quast2json;
    results2json as busco2json
} from "../modules/results2json.nf"
include {busco_parser} from "../modules/local/result_extractor.nf"

workflow assembly_qc {
    take: 
        reads
        assembly
        reference
        db
        lineage
        platform
        extra_params
    main:
        quast(
            reads
                .join(assembly) 
                .join(reference),
            platform,
            extra_params.quast
        )
        quast2json(quast.out.for_json, "quast")
        
        busco(assembly, file(db), lineage, extra_params.busco)
        busco2json(busco.out.for_json, "busco")

        // Transform busco results
        busco_parser(busco2json.out.json)
    emit:
        results = quast.out.results.join(busco.out.results)
        json = quast2json.out.json
            .join(busco_parser.out.json)
}
