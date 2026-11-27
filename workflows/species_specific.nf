/* species_specific: analysis for specific species

input:
    tuple: sample name, path to assembly
    str: species
    str: genus
    int: typing coverage cutoff value for ectyper
    int: typing identity cutoff value for ectyper
    str: extra parameters

output:
    tuple: sample name, path to JSON files
*/

include {ectyper} from "../modules/ectyper.nf"
include {emmtyper} from "../modules/emmtyper.nf"
include {legsta} from "../modules/legsta.nf"
include {mykrobe} from "../modules/mykrobe.nf"
include {sccmec} from "../modules/sccmec.nf"
include {seqsero2} from "../modules/seqsero2.nf"
include {spatyper} from "../modules/spatyper.nf"
include {hicap} from "../modules/hicap.nf"
include {
    results2json as ectyper2json;
    results2json as emmtyper2json;
    results2json as seqsero2json;
    results2json as sccmec2json; 
    results2json as spatyper2json; 
    results2json as legsta2json; 
    results2json as mykrobe2json;
    results2json as tbprofiler2json;
    results2json as hicap2json
    results2json as shigatyper2json
    results2json as shigatypergene2json
    results2json as lissero2json

} from "../modules/results2json.nf"
include {tbprofiler_extractor} from "../modules/local/result_extractor.nf"
include {tbprofiler} from "../modules/tbprofiler.nf"
include {shigatyper} from "../modules/shigatyper.nf"
include {lissero} from "../modules/lissero.nf"

workflow species_specific {
    take:
        assembly
        reads
        species
        genus
        typing_coverage_cutoff
        typing_identity_cutoff
        tbprofiler_db
        extra_params
    main:
        sample_prefix = assembly
            .map{ tuple -> tuple[0] }

        // ecoli serotyping
        ectyper(assembly.join(species),
                typing_coverage_cutoff,
                typing_identity_cutoff,
                extra_params.ectyper
        )
        ectyper2json(ectyper.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "ectyper")

        // TB profiler
        tbprofiler(reads.join(species), tbprofiler_db, params.platform, extra_params.tbprofiler)
        tbprofiler2json(tbprofiler.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "tbprofiler")

        tbprofiler_extractor(tbprofiler.out.results)
        // TB lineages and resistance mutations
        mykrobe(assembly.join(species), 
                typing_coverage_cutoff, 
                extra_params.mykrobe)
        mykrobe2json(mykrobe.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "mykrobe")
        //mykrobe_parser(mykrobe2json.out.json)

        // salmonella serotyping
        seqsero2(assembly.join(genus), extra_params.seqsero2)
        seqsero2json(seqsero2.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "seqsero2")

        // staphylococcus spa and sccmec typing
        spatyper(assembly.join(species), extra_params.spatyper)
        spatyper2json(spatyper.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "spatyper")

        sccmec(assembly.join(species), extra_params.sccmec)
        sccmec2json(sccmec.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "sccmec")

        // Streptococcus pyogenes emm typing
        emmtyper(assembly.join(species), extra_params.emmtyper)
        emmtyper2json(emmtyper.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "emmtyper")

        // legionella pneumophila sequence based typing
        legsta(assembly.join(species), extra_params.legsta)
        legsta2json(legsta.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "legsta")

        // haemophilus influenzae serotyping
        hicap(assembly.join(species), extra_params.hicap)
        hicap2json(hicap.out.for_json.ifEmpty([sample_prefix, file("json_empty")]), "hicap")
        
        //shigatyper
        shigatyper(reads.join(species), params.platform, extra_params.shigatyper)
        shigatyper2json(shigatyper.out.for_json, "shigatyper")
        shigatypergene2json(shigatyper.out.for_json_gene, "shigatyper_hits")

        //lissero
        lissero(assembly.join(species), extra_params.lissero)
        lissero2json(lissero.out.for_json, "lissero")

    emit:
        json = sample_prefix
            .join(ectyper2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(mykrobe2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(tbprofiler2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(seqsero2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(sccmec2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(spatyper2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(legsta2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(emmtyper2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(hicap2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(shigatyper2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(shigatypergene2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
            .join(lissero2json.out.json.ifEmpty([sample_prefix, file("json_empty")]))
}

