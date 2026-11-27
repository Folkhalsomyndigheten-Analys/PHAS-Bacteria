/*
PIPELINE SPECIFIC MODULES

Needs implementation of:
- primary_result
- secondary_result
- lqs
- sqs
- process_extra

Implement here any process that requires reformatting or parsing of the json results 
from the previous steps.

*/

/* primary_result: Gets primary result

input:
    tuple: sample prefix, path to reads
output:
    tuple: sample prefix, value in stdout
*/
process primary_result {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import re
        import sys
        import pandas as pd

        infile = "${results}/${prefix}_mlst.json"

        try:
            check_file = os.path.getsize(infile)
            if(check_file == 0):
                print("Not available.", end="")
                quit()
        except Exception as e:
            print("Not available.", end="")
            quit()

        with open(infile, 'r') as infile:
            json_data = json.load(infile)
        
        try:
            st = json_data[0]["sequence_type"]
            print(st, end="")
        except Exception as e:
            print("Not available.", end="")
        
        """

}

/* secondary_result: Gets secondary result

input:
    tuple: sample prefix, path to amrfinder results
output:
    tuple: sample prefix, value in stdout
*/
process secondary_result {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import sys
        import pandas as pd

        infile = "${results}/${prefix}_amr.tsv"
        try:
            df = pd.read_csv(infile, sep='\\t')

            class_list = [x.strip() for x in df.Class.dropna().unique()]
            class_list = ','.join(class_list)
            class_list = class_list.replace("\\n", "")
            print(class_list, end="")
        except Exception as e:
            print("Not available.", end="")
        """
}

/* lqs: calculates the Library Quality Score

    input:
        tuple: sample prefix, path to QUAST output, path to BUSCO output
    output:
        tuple: sample prefix, value in stdout
*/
process lqs {
    input:
        tuple val(prefix), path(quast_output), path(busco_output)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/python3
        import os
        import sys

        fl = "${quast_output}/reads_stats/reads_report.tsv"
        if not os.path.exists(fl):
            print(0, end="")
            quit()
        with open(fl, 'r') as hdl: 
            lns = hdl.readlines() 
        cov  = [line for line in lns if line.startswith("Reference coverage >= 10x")]
        if len(cov) > 0:
            lqs = float(cov[0][:-1].split("\t")[1])
        else: 
            lqs = 0

        with open("${prefix}_lqs.txt", 'w') as f:
            print(lqs, end="")
        """
}

/* sqs: calculates the Sequencing Quality Score

    input:
        tuple: sample prefix, path to fastqc files
    output:
        tuple: sample prefix, value in stdout
*/
process sqs {

    input:
        tuple val(prefix), path(reads)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/python3
        import os
        import sys
        import zipfile
        def calculate_sqs_int(flzip):
            try: 
                with zipfile.ZipFile(flzip, 'r') as archive:
                    lns = archive.open(os.path.basename(flzip).replace(".zip","") + '/fastqc_data.txt').readlines()
                for i in range(0,len(lns)):
                    if lns[i].decode().startswith(">>Per sequence quality scores"):
                        idxStart = i + 2
                        break         
                idxEnd = lns[idxStart:].index(">>END_MODULE\\n".encode("UTF-8")) + idxStart
                lns = lns[idxStart:idxEnd]
                ctTot = ctQ20 = 1
                for i in range(1,len(lns)):
                    [qual,count] = lns[i].decode()[:-1].split("\t")
                    ctTot += float(count)
                    if int(qual) > 20:
                        ctQ20 += float(count)
                sqs = 100 * ctQ20/ctTot
                return(sqs)
            except Exception as e: 
                print(e, end="")
                print("SQS ERROR: "+flzip, end="")
                return(0)

        res = 0
        res1 = None
        res2 = None

        file1 = "${reads[0]}"
        file2 = "${reads[1]}"

        if os.path.exists(file1):
            res1 = calculate_sqs_int(file1)

        if os.path.exists(file2):
            res2 = calculate_sqs_int(file2)

        if res1 is not None and res2 is not None:
            res = (res1 + res2)/2
        elif res1 is not None and res2 is None:
            res = res1

        with open("${prefix}_sqs.txt", 'w') as f:
            print(str(res), end="")
        """
}

/* busco_parser: reformat busco results

input:
    tuple: sample prefix, path to busco json
output:
    tuple: sample prefix, path to parsed busco json
*/
process busco_parser {

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_busco_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/python3
        import os
        import json

        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        busco_data = data_json["busco"]["data"]

        # extract lineage_dataset and results to use those values directly
        lineage_dataset = busco_data["lineage_dataset"]
        results = busco_data["results"]
        metrics = busco_data["metrics"]

        # delete the keys
        del busco_data["lineage_dataset"]
        del busco_data["results"]
        del busco_data["metrics"]

        # update
        busco_data.update(lineage_dataset)
        busco_data.update(results)
        busco_data.update(metrics)
        data_json["busco"]["data"] = busco_data

        # write to file
        with open("${prefix}_busco_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)

        """
}

/* bakta_parser: reformat bakta results

input:
    tuple: sample prefix, path to bakta json
output:
    tuple: sample prefix, path to parsed bakta json
*/
process bakta_parser {

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_bakta_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/python3
        import os
        import json

        def cleanup(data, columns):
            # remove extra columns
            for key in data.keys():
                if key not in columns:
                    del data[key]

            # if columns are missing, add them
            for col in columns:
                if col not in data.keys():
                    data[col] = None
            return data

        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        bakta_data = data_json["bakta"]["data"]

        # extract lineage_dataset and results to use those values directly
        genome = bakta_data["genome"]
        stats = bakta_data["stats"]
        features = bakta_data["features"]
        sequences = bakta_data["sequences"]

        # delete the keys
        del bakta_data["genome"]
        del bakta_data["stats"]
        del bakta_data["features"]
        del bakta_data["sequences"]

        # check bakta columns
        #bakta_features_cols = ["type","contig","start","stop","strand","frame","gene","product",
        #"db_xrefs","nt","aa","aa_hexdigest","start_type","rbs_motif","ups","ips","psc",
        #"pscc","genes","id","locus","expert","length","score","evalue","label","truncated","pseudo",
        #"pseudogene","class","amino_acid","anti_codon","anti_codon_pos","hypothetical","seq_stats",
        #"pfams","coverage","exception","sample_name","run_name","repeats","spacers","spacer_length",
        #"repeat_length","repeat_consensus"]

        #features = cleanup(features, bakta_features_cols)

        # update
        bakta_data.update(genome)
        bakta_data.update(stats)
        data_json["bakta_features"] = {"data": features}
        data_json["bakta_sequences"] = {"data": sequences}

        # write to file
        with open("${prefix}_bakta_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)

        """
}

/* fastp_parser: reformat bakta results

input:
    tuple: sample prefix, path to fastp json
output:
    tuple: sample prefix, path to parsed fastp json
*/
process fastp_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_fastp_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import pandas as pd

        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        fastp_data = data_json["fastp"]["data"]

        # unnest summary
        summary = pd.json_normalize(fastp_data["summary"], max_level=1)
        summary = summary.to_dict(orient='records')[0]
        del fastp_data["summary"]
        fastp_data.update(summary)

        # unnest filtering result
        filtering_result = {"filtering_result." + str(key): val for key, val in fastp_data["filtering_result"].items()}
        del fastp_data["filtering_result"]
        fastp_data.update(filtering_result)

        fastp_data["duplication.rate"] = fastp_data["duplication"]["rate"]
        del fastp_data["duplication"]

        # If it is single end, then fill the missing fields with 0 or {}
        # It avoids downstream column missmatch
        pe_list = [
            "insert_size", 
            "adapter_cutting", 
            "read2_before_filtering", 
            "read2_after_filtering"
            ]
        # unused column "polyx_trimming"
        
        for key in pe_list:
            if key not in fastp_data.keys():
                fastp_data[key] = {}

        if "before_filtering.read2_mean_length" not in fastp_data.keys():
            fastp_data["before_filtering.read2_mean_length"] = 0

        if "after_filtering.read2_mean_length" not in fastp_data.keys():
            fastp_data["after_filtering.read2_mean_length"] = 0

        data_json["fastp"]["data"] = fastp_data



        # write to file
        with open("${prefix}_fastp_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)

        """
}

/* fastplong_parser: flatten nested fastplong json for downstream cleanup

input:
    tuple: sample prefix, path to fastplong json
output:
    tuple: sample prefix, path to parsed fastplong json
*/
process fastplong_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_fastplong_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json
        import pandas as pd

        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        fastplong_data = data_json["fastplong"]["data"]

        # Drop large per-cycle histograms; keep summary-level metrics
        for key in ["read_before_filtering", "read_after_filtering"]:
            if key in fastplong_data:
                del fastplong_data[key]

        # unnest summary
        summary = pd.json_normalize(fastplong_data["summary"], max_level=1)
        summary = summary.to_dict(orient='records')[0]
        del fastplong_data["summary"]
        fastplong_data.update(summary)

        # unnest filtering result
        filtering_result = {
            "filtering_result." + str(key): val
            for key, val in fastplong_data["filtering_result"].items()
        }
        del fastplong_data["filtering_result"]
        fastplong_data.update(filtering_result)

        if "adapter_cutting" not in fastplong_data:
            fastplong_data["adapter_cutting"] = {}

        data_json["fastplong"]["data"] = fastplong_data

        with open("${prefix}_fastplong_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)
        """
}

/* hostile_parser: unwrap hostile JSON array summary for downstream cleanup

input:
    tuple: sample prefix, path to hostile json
output:
    tuple: sample prefix, path to parsed hostile json
*/
process hostile_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_hostile_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json

        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        hostile_data = data_json["hostile"]["data"]
        if isinstance(hostile_data, list):
            hostile_data = hostile_data[0] if hostile_data else {}

        # Drop verbose absolute paths; keep summary metrics
        for key in [
            "fastq1_in_path",
            "fastq2_in_path",
            "fastq1_out_path",
            "fastq2_out_path",
        ]:
            if key in hostile_data:
                del hostile_data[key]

        data_json["hostile"]["data"] = hostile_data

        with open("${prefix}_hostile_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)
        """
}

/* platon_parser: reformat platon results

input:
    tuple: sample prefix, path to platon json
output:
    tuple: sample prefix, path to parsed platon json
*/

process platon_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_platon_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import pandas as pd

        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile)


        platon_data = data_json["platon"]["data"]

        if len(platon_data) == 0:
            with open("${prefix}_platon_parsed.json", 'w') as outfile:
                json.dump(data_json, outfile, indent=2)
            quit()

        # Transform platon data
        platon_json = []
        for k,v in data_json["platon"]["data"].items():
            platon_json.append(v)
            
        data_json["platon"]["data"] = platon_json

        # write to file
        with open("${prefix}_platon_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)

        """
}


/* tbprofiler_extractor: extract tbprofiler results

input:
    tuple: sample prefix, path to tbprofiler json
output:
    tuple: sample prefix, path to extracted tbprofiler tsv tables
*/
process tbprofiler_extractor {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_tbprofiler/${prefix}_tbprofiler_*.json"), emit: tbprofiler_json, optional: true
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import pandas as pd

        DRUGS_TO_REPORT = [
            "isoniazid",
            "rifampicin",
            "ethambutol",
            "pyrazinamide",
            "moxifloxacin",
            "levofloxacin",
            "amikacin",
            "bedaquiline",
            "clofazimine",
            "delamanid",
            "pretomanid",
            "linezolid",
            "ethionamide",
            "para-aminosalicylic_acid",
            "cycloserine"
        ]

        # check file
        check_file = os.path.getsize("${json}")
        if(check_file == 0):
            print("Not available.", end="")
            quit()

        # create folder
        os.makedirs("${prefix}_tbprofiler")

        # outfiles
        drug_json = "${prefix}_tbprofiler/${prefix}_tbprofiler_drug.json"
        gene_json = "${prefix}_tbprofiler/${prefix}_tbprofiler_gene.json"


        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        dr_variants = data_json["dr_variants"]
        other_variants = data_json["other_variants"]

        # write all records in one dictionary
        drug_dictionary = {}
        for a in DRUGS_TO_REPORT:
            drug_dictionary[a] = []

        # loop through dr records and fill the drug_dictionary only with the 
        # drugs we want to report
        for record in dr_variants:
            if len(record["drugs"]) == 0:  
                continue

            for drug in record["drugs"]:
                print(drug)
                if drug["drug"] not in DRUGS_TO_REPORT:
                    continue
                if drug["drug"] not in drug_dictionary:
                    drug_dictionary[drug["drug"]] = []

                drug_dictionary[drug["drug"]].append({
                    "Gen": record['gene'],
                    "Mutation": record['protein_change'],
                    "Djup": record['depth'],
                    "Frekvens (%)": record['freq'],
                    "Klassificering/Genotypisk resistens": drug.get('fohm-klassificering', "") + "/" + drug.get('confers', "")
                })

                # create two table lists
        table_1 = []
        table_2 = []

        # loop through the drug_dictionary and fill the tables
        # loop once, fill twice
        for drug in drug_dictionary.keys():
            res_1 = {"Preparat": drug, "Gen + Mutation": ""}
            res_2 = {"Preparat": drug, "Gen": "", "Mutation": "", "Djup": "", "Frekvens (%)": "", "Klassificering/Genotypisk resistens": ""}

            for record in drug_dictionary[drug]:
                res_1['Gen + Mutation'] += f"{record['Gen']} {record['Mutation']}; "

                # if there is no gen, skip
                if not record['Gen']:
                    continue
                res_2['Gen'] = record['Gen']
                res_2['Mutation'] = record['Mutation']
                res_2['Djup'] = record['Djup']
                res_2['Frekvens (%)'] = record['Frekvens (%)']
                res_2['Klassificering/Genotypisk resistens'] = record['Klassificering/Genotypisk resistens']

            table_1.append(res_1)
            # if the record has no gen, skip
            if not res_2['Gen']:
                    continue
            table_2.append(res_2)

        with open(drug_json, 'w') as outfile:
            json.dump(table_1, outfile, indent=2)

        with open(gene_json, 'w') as outfile:
            json.dump(table_2, outfile, indent=2)



        """
}

/* process_extra: Process extra data

input:
    tuple: sample prefix, path to extra data, path to fastqc json
output:
    tuple: sample prefix, path to extra json file
*/
process process_extra {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(extra_data), path(fastqc_json)
    output:
        tuple val(prefix), path("${prefix}_extra.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import re
        import sys
        import pandas as pd

        infile = "${extra_data}"

        output_extra = {}

        try:
            check_file = os.path.getsize(infile)
            if(check_file > 0):
                with open(infile, 'r') as ifile:
                    output_extra = json.load(ifile)
        except Exception as e:
            pass
        
        # add fastqc data
        with open("${fastqc_json}", 'r') as ifile:
            fastqc_json = json.load(ifile)

        output_extra.update(fastqc_json)

        # output file
        with open("${prefix}_extra.json", 'w') as outfile:
            json.dump(output_extra, outfile, indent=2)
        """

}