/* results2json: Takes process output files in formats .tab, .tsv, .csv, 
   .json, .html and .nwk, or other file separated by tabs, and creates json file.

input:
    tuple: sample name, output file from process, tool version
    str: process name (important if running tools more than once)
        names the output file main json field
output:
    tuple: sample name, process_name.json
*/ 
process results2json {
    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results_file), path(version) 
        val(process_name)
    output:
        tuple val(prefix), path("${process_name}.json"), optional: true, emit: json
    script:
        """
#!/usr/bin/env python
from base64 import b64encode
import json
import os
import re
import sys
import pandas as pd
print(f"Python Version: {sys.version}")

input_file = "${results_file}"

process_type = "tab2json"

# Check if file exists or produce empty json
if not os.path.exists(input_file):
    process_json = {}
    process_type = "json2json"
else:
    # Check if file is empty
    check_file = os.path.getsize("${results_file}")
    if(check_file > 0):

        # Different file types require different read functions
        if input_file.endswith('.tsv') or input_file.endswith('.tab'):
            df = pd.read_csv("${results_file}", sep='\\t')
            process_type = "tab2json"
        elif input_file.endswith('.csv'):
            df = pd.read_csv("${results_file}")
            process_type = "tab2json"
        elif input_file.endswith('.json'):
            with open("${results_file}", 'r') as infile:
                process_json = json.load(infile)
            process_type = "json2json"
        # Not ready yet
        elif input_file.endswith('.html') or input_file.endswith('.nwk'):
            process_type = "html2json"
            with open(input_file, 'rb') as file:
                html_string = file.read()
                #html_string = html_string.encode('unicode-escape')
          
        else:
            # No common extension, assume TAB and try to guess the separator
            if "${process_name}" == "krakenuniq":
                df = pd.read_csv("${results_file}", sep=None, comment='#')
            else: 
                df = pd.read_csv("${results_file}", sep=None)
            process_type = "tab2json"

    else: # if file is empty produce empty json
        process_json = {}
        process_type = "json2json"      

# Process versions
try: 
    with open("${version}", 'r') as infile:
        version_list = infile.readlines()
        print(version_list)

    version_list = [x.strip() for x in version_list]
except Exception as es:
    print(str(es))
    version_list = [""]

# Convert to JSON

json_output = "${process_name}.json"

# Orientation
# records is used when multiple lines are the output
# [
#     {
#         "col 1": "a",
#         "col 2": "b"
#     },
#     {
#         "col 1": "c",
#         "col 2": "d"
#     }
# ]
# 
# If there is only one record, we should directly fetch 

if process_type == "tab2json":
    json_res = df.to_json(orient="records", indent=2)
    json_res = json.loads(json_res)
elif process_type == "json2json":
    json_res = process_json
elif process_type == "html2json":
    html_base64_bytes = b64encode(html_string)

    html_base64_string = html_base64_bytes.decode('utf-8')
    json_res = {"file": html_base64_string}
# fill the data field
# core json structure

core = {"${process_name}": {"data":json_res, "version":version_list} }


# output file
with open(json_output, 'w') as outfile:
    json.dump(core, outfile, indent=2)

        """
}

/* fastqc2json: Converts fastqc results into json format
    Extracts the zip, reads the fastqc_data.txt and creates a 
    json file with the data
    Integrates the version number of the fastqc tool

input:
    tuple: sample name, output file from fastqc, tool version
    str: process name (important if running fastqc more than once)
output:
    tuple: sample name, fastqc json
*/ 
process fastqc2json {
    container "quay.io/biocontainers/pandas:1.5.2" //"python:latest"
    input:
        tuple val(prefix), path(fastqc_out), path(version)
        val(process_name)
    output:
        tuple val(prefix), path("${prefix}_${process_name}.json"), emit: json
    script:
    """
    #!/usr/bin/env python
    from io import StringIO
    import os
    import sys
    import json
    import zipfile

    import pandas as pd

    core = {"${process_name}": {"data":{}, "version":[]} }
    
    def extract_field(flzip, field, is_table=True, skip_rows=0):
        try: 
            archive = zipfile.ZipFile(flzip, 'r')
            lns = archive.open(os.path.basename(flzip).replace(".zip","") + '/fastqc_data.txt').readlines()
            for i in range(0,len(lns)):
                if lns[i].decode().startswith(">>" + field):
                    idxStart = i
                    break         
            idxEnd = lns[idxStart:].index(">>END_MODULE\\n".encode("UTF-8")) + idxStart
            lns = lns[idxStart+1+skip_rows:idxEnd]
            
            res = [x.decode() for x in lns]
            res[0] = res[0].strip("#")
            if is_table:
                res = ''.join(res)
                csvStringIO = StringIO(res)
                df = pd.read_csv(csvStringIO, sep='\t')
                json_res = df.to_json(orient="records", indent=2)
                # json_res is a list of dictionaries (JSON: array of objects)
                # if there is only one record, let's get the first element
                json_res = json.loads(json_res)
                if len(json_res) == 1:
                    json_res = json_res[0]
                print(res)
                return(json_res)
            else:
                json_res = {}
                for i in range(0,len(res)):
                    key, value = res[i].split("\\t")
                    json_res[key] = value.strip()
                return(json_res)
        except Exception as e: 
            print(e)
            print("SQS ERROR: "+flzip)
            return(0)

    res = 0
    res1 = None
    res2 = None

    file1 = "${fastqc_out[0]}"
    file2 = "${fastqc_out[1]}"


    fields_of_interest = [
        "Per sequence quality scores", 
        "Per base sequence quality",
        "Per base sequence content",
        "Per sequence GC content",
        "Per base N content"
        "Sequence Length Distribution",
        "Sequence Duplication Levels", 
        "Overrepresented sequences",
        "Adapter Content",
        "Basic Statistics"]

    if os.path.exists(file1):
        core["${process_name}"]["data"]["read_1"] = {
            "basic_statistics": extract_field(file1, "Basic Statistics", is_table=False),
            "sequence_quality_scores": extract_field(file1, "Per sequence quality scores"),
            "base_sequence_quality": extract_field(file1, "Per base sequence quality"),
            "base_sequence_content": extract_field(file1, "Per base sequence content"),
            "sequence_gc_content": extract_field(file1, "sequence GC content"),
            "base_n_content": extract_field(file1, "Per base N content"),
            "sequence_length_distribution": extract_field(file1, "Sequence Length Distribution"),
            "sequence_duplication_levels": extract_field(file1, "Sequence Duplication Levels", skip_rows=1),
            "overrepresented_sequences": extract_field(file1, "Overrepresented sequences"),
            "adapter_content": extract_field(file1, "Adapter Content")
            }


    if os.path.exists(file2):
        core["${process_name}"]["data"]["read_2"] = {
            "basic_statistics": extract_field(file2, "Basic Statistics", is_table=False),
            "sequence_quality_scores": extract_field(file2, "Per sequence quality scores"),
            "base_sequence_quality": extract_field(file2, "Per base sequence quality"),
            "base_sequence_content": extract_field(file2, "Per base sequence content"),
            "sequence_gc_content": extract_field(file2, "sequence GC content"),
            "base_n_content": extract_field(file2, "Per base N content"),
            "sequence_length_distribution": extract_field(file2, "Sequence Length Distribution"),
            "sequence_duplication_levels": extract_field(file2, "Sequence Duplication Levels", skip_rows=1),
            "overrepresented_sequences": extract_field(file2, "Overrepresented sequences"),
            "adapter_content": extract_field(file2, "Adapter Content")
            }

    #core["additional_data"]["fastqc"]["version"] = [res1, res2]



    with open("${version}", 'r') as versionfile:
        version = versionfile.readlines()
        
    core["${process_name}"]["version"] = [x.strip() for x in version]

    with open("${prefix}_${process_name}.json", 'w') as outfile:
        json.dump(core, outfile, indent=2)
    
    """
}

/* vcf2tsv: Convert vcf file format to tsv. Pipe to results2json to create a 
.json. 

input:
    tuple: sample name, vcf output file, tool version
output:
    tuple: sample name, vcf .tsv file, version file 
*/
process vcf2tsv {
    container "quay.io/biocontainers/pandas:1.5.2" 
    input:
        tuple val(prefix), path(vcf), path(version)
    output:
        tuple val(prefix), path("${prefix}_vcf.tsv"), path(version), emit: for_json
    script:
        """
#!/usr/bin/env python

import pandas as pd
import re

vcf_file = '${vcf}'
f = open(vcf_file, 'r')
vcf = f.readlines()

# read header 
header = [x for x in vcf if '##' in x]

# read table
tbl = pd.read_csv(vcf_file, sep='\\t', header=len(header))

# add header as separate columns in the table to be able to parse 
# everything as at table
info_desc = [x for x in header if 'INFO' in x]
format_desc = [x for x in header if 'FORMAT' in x]
filter_desc = [x for x in header if 'FILTER' in x]
meta = [x for x in header if not re.search('INFO|FORMAT|FILTER', x)]

tbl["INFO_KEY"] = ''.join(info_desc).replace('\\n', ',')
tbl["FORMAT_KEY"] = ''.join(format_desc).replace('\\n', ',')
tbl["FILTER_KEY"] = ''.join(filter_desc).replace('\\n', ',')
tbl["META_INFO"] = ''.join(meta).replace('\\n', ',')

# write file 
tbl.to_csv("${prefix}_vcf.tsv", sep="\t", index=False, encoding="UTF-8")
        """
}

