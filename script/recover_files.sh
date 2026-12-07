#!/bin/bash
# Recover aligned BAMs and logs from Nextflow work/ directories
# back to results/aligned/ribo/ and results/aligned/rna_cleaned/
set -euo pipefail

BASEDIR="/work/SCCC/s441857/neoantigen"
RIBO_OUT="$BASEDIR/results/aligned/ribo"
RNA_CLEANED_OUT="$BASEDIR/results/aligned/rna_cleaned"

mkdir -p "$RIBO_OUT" "$RNA_CLEANED_OUT"

echo "=== Copying Ribo STAR alignments to $RIBO_OUT ==="

# Latest successful (exit code 0) ALIGN_RIBO_STAR outputs per sample
declare -A RIBO_DIRS=(
  [LC001_normal]="$BASEDIR/work/3b/a92f63f1436be250cb2744913579d8"
  [LC001_tumor]="$BASEDIR/work/05/248600ddd2043852164756d8d132df"
  [LC033_normal]="$BASEDIR/work/16/cf239746b72fd1c0e88c60921d72e2"
  [LC033_tumor]="$BASEDIR/work/d4/e5dea4416f10f8c9b1d9ce68c8046e"
  [LC034_normal]="$BASEDIR/work/02/90638eafb6b968715d3897067d05bb"
  [LC034_tumor]="$BASEDIR/work/40/0a822cc78750734ee2030bf2a45912"
  [LC501_normal]="$BASEDIR/work/58/862f476c1e36fbc2b21843f503cbda"
  [LC501_tumor]="$BASEDIR/work/a4/7036cfc79d638b65474b5cb80ba4ce"
  [LC502_normal]="$BASEDIR/work/07/c9f27525ac606330b7a072f58285b4"
  [LC502_tumor]="$BASEDIR/work/c6/156ba4f0884deef68b557e3212c892"
  [LC505_normal]="$BASEDIR/work/d7/9379d2b5da79509d9a5eb17e05181d"
  [LC505_tumor]="$BASEDIR/work/54/e067dde2ca0608f46d38bf10d89c43"
  [LC506_normal]="$BASEDIR/work/90/98d14829abc899ed162cca3a5b2b28"
  [LC506_tumor]="$BASEDIR/work/69/613c2812b67554f96fe74021f28bb3"
  [LC507_normal]="$BASEDIR/work/a1/126eb9429b73d15570895f06fd44aa"
  [LC507_tumor]="$BASEDIR/work/6e/ad6613b61ff285555cb4b89989dbf4"
  [LC508_normal]="$BASEDIR/work/b8/1173b1b4a6ebfe88acbb8ab2dde42f"
  [LC508_tumor]="$BASEDIR/work/6f/72b9e40d6f71fbbd7fdedc1e94591b"
  [LC509_normal]="$BASEDIR/work/86/6cc4d1c59b33364e28861504e4e676"
  [LC509_tumor]="$BASEDIR/work/56/9fa0c1a84a02e78aa60ddcc121a056"
)

for sample in "${!RIBO_DIRS[@]}"; do
  dir="${RIBO_DIRS[$sample]}"
  echo "  $sample from $dir"
  cp -L "$dir/${sample}_Ribo_Aligned.sortedByCoord.out.bam"     "$RIBO_OUT/" 2>/dev/null || echo "    WARN: BAM missing"
  cp -L "$dir/${sample}_Ribo_Aligned.sortedByCoord.out.bam.bai" "$RIBO_OUT/" 2>/dev/null || echo "    WARN: BAI missing"
  cp -L "$dir/${sample}_Ribo_Log.final.out"                     "$RIBO_OUT/" 2>/dev/null || echo "    WARN: Log missing"
done

echo ""
echo "=== Copying SplitNCigarReads outputs to $RNA_CLEANED_OUT ==="

# Latest successful (exit code 0) SPLIT_NCIGAR_READS_GATK outputs per sample
declare -A SPLIT_DIRS=(
  [LC001_normal]="$BASEDIR/work/d6/fa7aba4332d4858ba7c5d1b87b95f8"
  [LC001_tumor]="$BASEDIR/work/1d/096c7149749f8ab05cadc052cc6fa4"
  [LC033_normal]="$BASEDIR/work/04/db1fb5ea4cf7f7e193410c590d3982"
  [LC033_tumor]="$BASEDIR/work/be/9e55b6d406b33ae221d1dc20afb26c"
  [LC034_normal]="$BASEDIR/work/67/939d6c5a8a0b291e5587e6786236ca"
  [LC034_tumor]="$BASEDIR/work/15/5d636cf5d5ccdeacecb866e9f13509"
  [LC501_normal]="$BASEDIR/work/dd/6eabb1c1a83e29af0775f21a00013d"
  [LC501_tumor]="$BASEDIR/work/d1/83cf3c4f0fb5bbc10745088bc1f08c"
  [LC502_normal]="$BASEDIR/work/ad/ecc34932cd64c3ec08558f88186cb8"
  [LC502_tumor]="$BASEDIR/work/e5/588818321f3d593af3d75d71a742f9"
  [LC505_normal]="$BASEDIR/work/78/5df61ee97daa1f6fd956aaa967743a"
  [LC505_tumor]="$BASEDIR/work/fc/0d8f8bac42271aec782691d2d3f923"
  [LC506_normal]="$BASEDIR/work/ce/1670a5256f0394e1219ce905cf86e1"
  [LC506_tumor]="$BASEDIR/work/d3/fbe6d665cbd7a137c6b469c66c36ef"
  [LC507_normal]="$BASEDIR/work/a2/59b0041551ac8eac27cf6c575befbc"
  [LC507_tumor]="$BASEDIR/work/4d/fda70265362896496104fa04b7c871"
  [LC508_normal]="$BASEDIR/work/97/9e0c5f41a6872f0118fcfdbe2ae0c3"
  [LC508_tumor]="$BASEDIR/work/69/33c411ce52ebf6faca8531bc006f5f"
  [LC509_normal]="$BASEDIR/work/ee/3f971a383f1c47b0875d749f5306fa"
  [LC509_tumor]="$BASEDIR/work/f5/012694e43ea56ecc00c80841f3fb87"
)

for sample in "${!SPLIT_DIRS[@]}"; do
  dir="${SPLIT_DIRS[$sample]}"
  echo "  $sample from $dir"
  cp -L "$dir/${sample}_split.bam" "$RNA_CLEANED_OUT/" 2>/dev/null || echo "    WARN: split BAM missing"
  cp -L "$dir/${sample}_split.bai" "$RNA_CLEANED_OUT/" 2>/dev/null || echo "    WARN: split BAI missing"
done

echo ""
echo "=== Done ==="
echo "Ribo files:"; ls -lh "$RIBO_OUT/" | head -5
echo "RNA cleaned files:"; ls -lh "$RNA_CLEANED_OUT/" | head -5
