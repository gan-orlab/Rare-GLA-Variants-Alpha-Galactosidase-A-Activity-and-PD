#!/bin/bash
# STEP 1 on the cluster: extract rs2071225 from the XWAS genotypes, then run the activity analysis.
# Usage: bash step1_cluster_run.sh
set -e
XWAS=/lustre09/project/6032411/leahc/leahc/GLA_XWAS/no_outliers_GLA_activity/GLA_XWAS/results/OCT_2026
OUT=/lustre09/project/6004655/COMMON/runs/senkkon/2026/GLA/fig1_rs2071225
mkdir -p $OUT
cp step1_cluster_rs2071225_activity.py $OUT/
cd $OUT

for s in males females combined; do
  plink --bfile $XWAS/Colu_chrX_$s --snp rs2071225 --recode A --allow-no-sex --out geno_$s
done

module load python scipy-stack
python step1_cluster_rs2071225_activity.py $XWAS
echo "Copy fig1A_boxstats.csv and rs2071225_activity_stats.csv to data/ (aggregate only)."
