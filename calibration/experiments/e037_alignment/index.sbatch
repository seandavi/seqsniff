#!/bin/bash
#SBATCH --job-name=ssalign-idx --partition=acpu --qos=cpu-normal --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=60G --time=04:00:00
# E037: host genomes and SortMeRNA index, built on the node's disk. Submit from KIT.
set -euo pipefail
KIT=$SLURM_SUBMIT_DIR; L=$(mktemp -d "$SLURM_SCRATCH/idx.XXXX"); trap 'rm -rf "$L"' EXIT; export HOME=$L; cd "$L"
declare -A G=([human]=hs1 [mouse]=mm39 [rat]=rn7 [cow]=bosTau9 [pig]=susScr11 [chicken]=galGal6 [zebrafish]=danRer11)
printf '>x\n%s\n' ACGTTGCAAGCTTGACCATGGACTTAGCCATGGATCCAAGTTCGATCGGATTACAGGCATGA > x.fa
"$KIT/env/bin/sortmerna" --ref "$KIT/ref/smr.fasta" --reads x.fa --workdir "$L/w" --idx-dir "$L/smr_idx" --threads 16 > idx.log 2>&1 || { tail idx.log; exit 1; }
rm -rf "$KIT/ref/smr_idx"; cp -r smr_idx "$KIT/ref/"; du -sh smr_idx
for h in "${!G[@]}"; do
  curl -sSf --retry 3 -o g.fa.gz "https://hgdownload.soe.ucsc.edu/goldenPath/${G[$h]}/bigZips/${G[$h]}.fa.gz"
  echo "$(sha256sum < g.fa.gz | cut -d' ' -f1) ${G[$h]}"
  "$KIT/bin/minimap2" -t 16 -x splice:sr -d sr.mmi g.fa.gz 2>/dev/null; "$KIT/bin/minimap2" -t 16 -x splice -d long.mmi g.fa.gz 2>/dev/null
  for k in sr long; do cp $k.mmi "$KIT/ref/$h.$k.mmi.part"; mv "$KIT/ref/$h.$k.mmi.part" "$KIT/ref/$h.$k.mmi"; done
  echo "$h done"
done
echo INDEXED
