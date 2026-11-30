#!/bin/bash
# Upload the staged data deposit to a Zenodo DRAFT record (never publishes).
#   ZENODO_TOKEN_FILE=~/zenodo_token.txt bash upload_to_zenodo.sh [deposition_id]
# Token: zenodo.org > Applications > Personal access token, scopes deposit:write
# + deposit:actions. It is read from the file and only ever sent as a header.
# With no deposition_id a new draft is created; its id/bucket are saved in
# $DEP/.zenodo_state so a re-run resumes, skipping files already uploaded with
# a matching md5. Run on a login node (compute nodes have no internet).
set -euo pipefail
DEP=${ZENODO_OUT:-$(cd "$(dirname "$0")/../.." && pwd)/zenodo_deposit}
API=https://zenodo.org/api
TOKEN_FILE=${ZENODO_TOKEN_FILE:?set ZENODO_TOKEN_FILE}
AUTH="Authorization: Bearer $(tr -d '[:space:]' < "$TOKEN_FILE")"
STATE=$DEP/.zenodo_state
json() { python3 -c "import json,sys; d=json.load(sys.stdin); print($1)"; }

if [ -n "${1:-}" ]; then
  ID=$1
  BUCKET=$(curl -sf -H "$AUTH" "$API/deposit/depositions/$ID" | json 'd["links"]["bucket"]')
elif [ -s "$STATE" ]; then
  read -r ID BUCKET < "$STATE"
else
  R=$(curl -sf -X POST -H "$AUTH" -H "Content-Type: application/json" -d '{}' "$API/deposit/depositions")
  ID=$(echo "$R" | json 'd["id"]'); BUCKET=$(echo "$R" | json 'd["links"]["bucket"]')
fi
echo "$ID $BUCKET" > "$STATE"
echo "[zenodo] draft deposition $ID (https://zenodo.org/uploads/$ID)"

# local path -> name in the record (Zenodo files are flat)
FILES=( "README.md|README.md"
        "flashier/softimpute_flash_300_qc_filtered.RDS|softimpute_flash_300_qc_filtered.RDS"
        "flashier/gsp_sample_scores.tsv.gz|gsp_sample_scores.tsv.gz"
        "flashier/gsp_junction_group_loadings.tsv.gz|gsp_junction_group_loadings.tsv.gz"
        "leafcutter_ds.tar|leafcutter_ds.tar"
        "genome_wide_fits/genes.tsv|genome_wide_fits_genes.tsv" )
for t in "$DEP"/genome_wide_fits/chr*.tar; do
  FILES+=( "genome_wide_fits/$(basename "$t")|genome_wide_fits_$(basename "$t")" )
done

# md5 of files already in the draft
EXIST=$(curl -sf -H "$AUTH" "$API/deposit/depositions/$ID/files" |
        json '"\n".join(f["filename"]+" "+f["checksum"] for f in d)' || true)

for pair in "${FILES[@]}"; do
  src=$DEP/${pair%%|*}; name=${pair##*|}
  md5=$(md5sum "$src" | cut -d' ' -f1)
  if grep -qx "$name $md5" <<< "$EXIST"; then echo "[zenodo] skip $name (already uploaded)"; continue; fi
  echo "[zenodo] uploading $name ($(du -h "$src" | cut -f1)) ..."
  got=$(curl -sf --retry 3 -H "$AUTH" --upload-file "$src" "$BUCKET/$name" | json 'd["checksum"]')
  if [ "$got" != "md5:$md5" ]; then echo "[zenodo] CHECKSUM MISMATCH $name: $got vs md5:$md5"; exit 1; fi
  echo "[zenodo] ok $name md5:$md5"
done
echo "[zenodo] all ${#FILES[@]} files uploaded and verified. Draft NOT published: https://zenodo.org/uploads/$ID"
