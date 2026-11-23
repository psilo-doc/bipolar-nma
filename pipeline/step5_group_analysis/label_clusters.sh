#!/bin/bash
# ---------------------------------------------------------------
# label_clusters.sh
# Adds anatomical labels to an FSL cluster output table
# using the Harvard-Oxford cortical atlas.
# ---------------------------------------------------------------

# === Input ===
cluster_table=$1
output_table=${2:-$(dirname "$cluster_table")/$(basename "$cluster_table" .txt)_labeled.txt}

if [[ ! -f "$cluster_table" ]]; then
  echo "❌ ERROR: Cluster table not found: $cluster_table"
  echo "Usage: bash label_clusters.sh <cluster_table.txt> [output_table.txt]"
  exit 1
fi

echo "🧠 Labeling clusters in: $cluster_table"
echo "📄 Output will be saved to: $output_table"
echo ""

# === Load FSL (Trillium) ===
module load StdEnv/2020
module load fsl/6.0.4
export PATH=$FSLDIR/bin:$PATH

# === Write header ===
echo -e "Cluster\tVoxels\tMAX\tMAXX\tMAXY\tMAXZ\tCOGX\tCOGY\tCOGZ\tRegion" > "$output_table"

# === Loop through each cluster (skip header) ===
awk 'NR>1 {print $1, $2, $3, $4, $5, $6, $7, $8, $9}' "$cluster_table" | while read cluster vox max maxx maxy maxz cogx cogy cogz; do
  coord="${maxx},${maxy},${maxz}"
  region=$(atlasquery -a "Harvard-Oxford Cortical Structural Atlas" -c "$coord" | head -n 1)
  if [[ "$region" == "(no label found)" || -z "$region" ]]; then
    region=$(atlasquery -a "Harvard-Oxford Subcortical Structural Atlas" -c "$coord" | head -n 1)
    [[ -z "$region" ]] && region="(no cortical/subcortical label found)"
  fi

  echo -e "$cluster\t$vox\t$max\t$maxx\t$maxy\t$maxz\t$cogx\t$cogy\t$cogz\t$region" >> "$output_table"
done

echo ""
echo "✅ Finished labeling. Output saved to:"
echo "   $output_table"
