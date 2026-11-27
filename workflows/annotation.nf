/* annotation: annotate bacterial samples

input:
    path: to assembly
    path: to bakta db
    str: sample species
    str: sequencing platform 
    path: to platon db
    path: to amrfinder db
    str: extra parameters
output:
    tuple: sample name, bakta results
    tuple: sample name, mlst results
    tuple: sample name, platon results
    tuple: sample name, amrfinder results
    tuple: sample name, json files
*/

include {bakta} from "../modules/bakta.nf"
include {mlst; mlst_to_tsv} from "../modules/mlst.nf"
include {platon} from "../modules/platon.nf"


include {amrfinder; amrfinder as amrfinder_liberal; get_amrfinder_organisms; refseeker_to_amrfinder} from "../modules/amrfinder.nf"
include {
    results2json as bakta2json;
    results2json as mlst2json;
    results2json as amr2json; 
    results2json as amrlib2json;
    results2json as platon2json;

} from "../modules/results2json.nf"
include {bakta_parser} from "../modules/local/result_extractor.nf"
include {platon_parser} from "../modules/local/result_extractor.nf"

workflow annotation {
    take:
        assembly
        bakta_db
        species
        platon_db
        amrfinderplus_db
        extra_params
   
    main:
        // Annotation
        bakta(
            assembly, 
            file(bakta_db),
            extra_params.bakta
        )
        bakta2json(bakta.out.for_json, "bakta")

        // Reformat bakta results, into
        // bakta, bakta_features, bakta_sequences
        bakta_parser(bakta2json.out.json)

        // Multilocus sequence typing
        mlst_input = assembly
            .join(species)
        mlst(mlst_input, extra_params.mlst)

        mlst_to_tsv(mlst.out.results)
        mlst2json(mlst.out.for_json, "mlst")

        // Plasmid detection
        platon(assembly.combine(Channel.value(file(platon_db))), extra_params.platon)
        platon2json(platon.out.for_json, "platon")
        platon_parser(platon2json.out.json)


        // Antimicrobial resistance gene detection
        get_amrfinder_organisms(file(amrfinderplus_db))
        refseeker_to_amrfinder(
            species, 
            get_amrfinder_organisms.out
        )
        amr_input = assembly
            .combine(Channel.value(file(amrfinderplus_db)))
            .join(refseeker_to_amrfinder.out)
        amrfinder(amr_input, extra_params.amrfinder)
        amr2json(amrfinder.out.for_json, "amrfinder")
        amrfinder_liberal(amr_input, extra_params.amrfinder_liberal)
        amrlib2json(amrfinder_liberal.out.for_json, "amrfinder_liberal")
    emit:
        bakta_results = bakta.out.results
        mlst_results = mlst_to_tsv.out
        platon_results = platon.out.results
        amrfinderplus_results = amrfinder.out.results
        json = bakta_parser.out.json
            .join(amr2json.out.json)
            .join(amrlib2json.out.json)
            .join(platon_parser.out.json)
            .join(mlst2json.out.json)
            
}