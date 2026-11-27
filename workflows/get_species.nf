/* get_species: identify sample's species

input:
    path: to assembly
    path: to referenceseeker db
    path: to taxonomy db
    path: to empty file
    str: extra parameters
output:
    tuple: sample name, referenceseeker results
    tuple: sample name, taxid
    tuple: sample name, reference
    tuple: sample name, species
    tuple: sample name, genus
    tuple: sample name, json files
*/

include {
    referenceseeker; 
    extract_best_hit; 
    extract_best_hit_path;
    taxid_to_species
    taxid_to_genus
} from "../modules/referenceseeker.nf"
include {results2json} from "../modules/results2json.nf"

workflow get_species {
    take:
        assembly
        referenceseeker_db
        taxonomy_db
        empty_file
        extra_params   
    main:
        referenceseeker(
            assembly,
            file(referenceseeker_db),
            extra_params.referenceseeker
        )
        results2json(referenceseeker.out.for_json, "referenceseeker")
        
        extract_best_hit(referenceseeker.out.results) 
        extract_best_hit_path(
            referenceseeker.out.results, 
            referenceseeker_db, 
            empty_file
        )   
        taxid_to_species(
            extract_best_hit.out.taxid, 
            file(taxonomy_db)
        )
        taxid_to_genus(
            extract_best_hit.out.taxid,
            file(taxonomy_db)
        )
    emit:
        refseeker = referenceseeker.out.results
        taxid = extract_best_hit.out.taxid
        reference = extract_best_hit_path.out.gcfid
        species = taxid_to_species.out.species
	    genus = taxid_to_genus.out.genus
        json = results2json.out.json
}
