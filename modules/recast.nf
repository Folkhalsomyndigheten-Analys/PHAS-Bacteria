/*
 * RECAST: single task that (1) lists schema folders under ${recast_schema_root}/${recast_schema_date}/
 *     via aws s3 ls (S3) or ls (local), (2) resolves species -> folder with staged catalog + recast,
 *     (3) syncs/copies only that subtree into recast_schema_staged/, (4) runs typing --schema-dir.
 *
 * Params: recast_schema_root = s3://bucket/.../PubMLST_schemas OR local parent of dated dirs;
 *         recast_schema_date  = e.g. 2025-12-02
 */
process recast {
    container 'marcelapereira/recast:0.0.6'

    input:
        tuple val(prefix), path(reads), val(species), path(schema_catalog)
        val(recast_schema_root)
        val(recast_schema_date)
        val(platform)
        val(extra_params)

    output:
        tuple val(prefix), path("${prefix}_recast.json"), emit: json
        tuple val(prefix), path("${prefix}_recast.json"), path("version.txt"), emit: for_json
        path("version.txt"), emit: version

    script:
        def read_type = platform == "nanopore" ? "nanopore" : (platform == "illumina" ? "illumina" : (platform == "hybrid_paired" ? "illumina" : "ion"))
        def reads_arg = reads instanceof List ? reads[0] : reads
        def species_sq = species.replace("'", "'\\''")
        def root_sq = recast_schema_root.replace("'", "'\\''")
        def date_sq = recast_schema_date.replace("'", "'\\''")
    """
    set -euo pipefail
    recast --version > version.txt 2>&1
    ROOT='${root_sq}'
    ROOT="\${ROOT%/}"
    DATE='${date_sq}'
    DATED="\${ROOT}/\${DATE}"
    mkdir -p recast_schema_staged

    if [[ "\${ROOT}" == s3://* ]]; then
        aws s3 ls "\${DATED}/" \\
            | awk '{print \$NF}' \\
            | sed 's|/\$||' \\
            | grep -v '^\$' > folders.txt || touch folders.txt
    else
        if [ ! -d "\${DATED}" ]; then
            echo "RECAST: dated schema directory not found: \${DATED}" >&2
            exit 1
        fi
        ls -1 "\${DATED}" > folders.txt
    fi

    set +e
    F=\$(recast resolve-schema-folder --taxon '${species_sq}' --schema-catalog ${schema_catalog} --available-folders folders.txt)
    rc=\$?
    set -e

    if [ "\$rc" -eq 0 ]; then
        printf '%s' "\$F" > recast_schema_staged/.recast_schema_folder_name
        if [[ "\${ROOT}" == s3://* ]]; then
            aws s3 sync "\${DATED}/\${F}/" recast_schema_staged/
        else
            cp -a "\${DATED}/\${F}/." recast_schema_staged/
        fi
        echo OK > recast_schema_staged/.recast_stage_status
    elif [ "\$rc" -eq 3 ]; then
        echo NO_SCHEMA > recast_schema_staged/.recast_stage_status
    elif [ "\$rc" -eq 4 ]; then
        echo AMBIGUOUS > recast_schema_staged/.recast_stage_status
    else
        exit "\$rc"
    fi

    STATUS=\$(cat recast_schema_staged/.recast_stage_status)
    if [ "\$STATUS" = "OK" ]; then
        SCHEMA_N=\$(cat recast_schema_staged/.recast_schema_folder_name)
        recast -u ${reads_arg} \\
            --schema-dir recast_schema_staged \\
            --schema-name "\$SCHEMA_N" \\
            --prefix ${prefix} \\
            --read-type ${read_type} \\
            --output-json ${prefix}_recast.json \\
            ${extra_params}
    elif [ "\$STATUS" = "NO_SCHEMA" ]; then
        recast emit-no-schema-json --prefix ${prefix} --taxon '${species_sq}' --output-json ${prefix}_recast.json --match-type no_schema
    elif [ "\$STATUS" = "AMBIGUOUS" ]; then
        recast emit-no-schema-json --prefix ${prefix} --taxon '${species_sq}' --output-json ${prefix}_recast.json --match-type ambiguous_schema
    else
        echo "recast: unknown stage status \$STATUS" >&2
        exit 1
    fi
    """
}

process recast_collect_csv {
    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        path(jsons)
    output:
        path("recast_results.csv"), emit: csv
    script:
        """
        python3 << 'PY'
import json, csv, glob, os
paths = glob.glob("*.json") or []
rows = []
for path in paths:
    try:
        with open(path) as fp:
            data = json.load(fp)
    except Exception:
        continue
    recast_block = data.get("recast", {})
    recs = recast_block.get("data", [])
    for r in recs:
        rows.append({
            "sample": str(r.get("sample", "")),
            "schema": str(r.get("schema", "")),
            "st": str(r.get("st", "")),
            "match_type": str(r.get("match_type", "")),
            "qc": str(r.get("qc", "")),
            "min_coverage": r.get("min_coverage"),
            "mean_coverage": r.get("mean_coverage"),
            "close_sts": str(r.get("close_sts", "")),
            "candidate_sts": str(r.get("candidate_sts", "")),
        })
if rows:
    keys = list(rows[0].keys())
    with open("recast_results.csv", "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
else:
    with open("recast_results.csv", "w", newline="") as out:
        out.write("sample,schema,st,match_type,qc,min_coverage,mean_coverage,close_sts,candidate_sts\\n")
PY
        """
}
