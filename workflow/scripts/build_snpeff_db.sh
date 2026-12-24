#!/usr/bin/env bash
# Build a SnpEff database for a viral reference genome.
#
#     bash workflow/scripts/build_snpeff_db.sh [DB_NAME] [ACCESSION]
#
# With an accession, fetches the GenBank record from NCBI. If resources/<DB_NAME>.gbk
# already exists it is used as is, so an in-house annotation can be dropped in.
#
# Requires the call environment:
#     conda env create -f workflow/envs/call.yaml -n viparse-call && conda activate viparse-call

set -euo pipefail

DB=${1:-virus_reference}
ACCESSION=${2:-}

DATA_DIR=$(dirname "$(readlink -f "$(command -v snpEff)")")/../share/snpeff*/data
DATA_DIR=$(echo $DATA_DIR)

mkdir -p resources "${DATA_DIR}/${DB}"

if [[ ! -s "resources/${DB}.gbk" ]]; then
  if [[ -z "${ACCESSION}" ]]; then
    echo "No resources/${DB}.gbk and no accession given." >&2
    echo "Either supply an accession as the second argument, or place a GenBank" >&2
    echo "record at resources/${DB}.gbk yourself." >&2
    exit 1
  fi
  echo "Fetching ${ACCESSION} from GenBank..."
  efetch -db nucleotide -id "${ACCESSION}" -format gbwithparts > "resources/${DB}.gbk"
  efetch -db nucleotide -id "${ACCESSION}" -format fasta > "resources/${DB}.fasta"
fi

cp "resources/${DB}.gbk" "${DATA_DIR}/${DB}/genes.gbk"

CONFIG=$(dirname "${DATA_DIR}")/snpEff.config
if ! grep -q "^${DB}.genome" "${CONFIG}"; then
  cat >> "${CONFIG}" <<EOF

# Added by build_snpeff_db.sh
${DB}.genome : ${DB}
EOF
fi

snpEff build -genbank -verbose "${DB}"

echo
echo "Built SnpEff database ${DB}."
echo "Set reference.snpeff_db to ${DB} in your config, and check that the gene"
echo "names SnpEff reports match the keys in the config's genes block."
