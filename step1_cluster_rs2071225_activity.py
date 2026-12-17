"""
STEP 1 (run on the cluster) - rs2071225 and alpha-Gal A activity, using EXACTLY the XWAS files.

Inputs (Leah's final XWAS run, results/OCT_2026):
  Colu_chrX_{males,females,combined}.bed/.bim/.fam   imputed chrX genotypes (hg38)
  {males_,females_,}pheno_GLA_activity.txt            FID IID activity (no header)
  covar_{males,females,combined}_Colu.txt             FID IID Age PD PC1..PC5 (header)
Genotypes are extracted first with PLINK (see step1_cluster_run.sh).

Outputs (aggregate only - safe to copy off the cluster):
  rs2071225_activity_stats.csv   N, genotype counts, beta (95% CI), P per sex
  fig1A_boxstats.csv             box-plot statistics for Figure 1A

Model = the XWAS model: activity ~ genotype + Age + PD + PC1-5, by sex.
  Males: carriers vs non-carriers (hemizygous; PLINK codes carriers as 2, so carrier = allele count > 0).
  Females: additive, per A allele (0/1/2).
  Combined: per allele, as in the XWAS (discovery P only).
"""
import sys
import pandas as pd
import statsmodels.formula.api as smf

XWAS = sys.argv[1]   # path to results/OCT_2026
FILES = {
    "males":    ("males_pheno_GLA_activity.txt",   "covar_males_Colu.txt"),
    "females":  ("females_pheno_GLA_activity.txt", "covar_females_Colu.txt"),
    "combined": ("pheno_GLA_activity.txt",         "covar_combined_Colu.txt"),
}
COVARS = " + Age + PD + PC1 + PC2 + PC3 + PC4 + PC5"


def load(group):
    pheno_file, covar_file = FILES[group]
    pheno = pd.read_csv(f"{XWAS}/{pheno_file}", sep=r"\s+", header=None).iloc[:, :3]
    pheno.columns = ["FID", "IID", "GLA"]
    pheno["GLA"] = pd.to_numeric(pheno.GLA, errors="coerce")
    covar = pd.read_csv(f"{XWAS}/{covar_file}", sep=r"\s+")
    geno = pd.read_csv(f"geno_{group}.raw", sep=r"\s+")
    geno = geno[["IID", geno.columns[-1]]].rename(columns={geno.columns[-1]: "A"})
    d = pheno[["IID", "GLA"]].merge(covar, on="IID").merge(geno, on="IID")
    return d.replace(-9, pd.NA).dropna(subset=["GLA", "A", "Age", "PD", "PC1", "PC2", "PC3", "PC4", "PC5"])


def fit(d, term):
    r = smf.ols("GLA ~ " + term + COVARS, d.astype({term: float, "GLA": float})).fit()
    lo, hi = r.conf_int().loc[term]
    return r.params[term], lo, hi, r.pvalues[term]


def box(x):
    q1, med, q3 = x.quantile([0.25, 0.5, 0.75])
    iqr = q3 - q1
    return dict(n=len(x), whislo=x[x >= q1 - 1.5 * iqr].min(), q1=q1, med=med, q3=q3, whishi=x[x <= q3 + 1.5 * iqr].max())


stats, boxes = [], []

m = load("males")
m["carrier"] = (m.A > 0).astype(int)
b, lo, hi, p = fit(m, "carrier")
stats.append(dict(group="males", model="carrier vs non-carrier", n=len(m), beta=b, lo=lo, hi=hi, p=p,
                  genotypes=f"G {int((m.carrier == 0).sum())} / A {int(m.carrier.sum())}",
                  age=f"{m.Age.mean():.2f} ({m.Age.std():.2f})"))
boxes += [dict(sex="males", genotype="G", **box(m.GLA[m.carrier == 0])),
          dict(sex="males", genotype="A", **box(m.GLA[m.carrier == 1]))]

f = load("females")
f["A"] = f.A.round()
b, lo, hi, p = fit(f, "A")
stats.append(dict(group="females", model="per allele", n=len(f), beta=b, lo=lo, hi=hi, p=p,
                  genotypes=f"GG {int((f.A == 0).sum())} / GA {int((f.A == 1).sum())} / AA {int((f.A == 2).sum())}",
                  age=f"{f.Age.mean():.2f} ({f.Age.std():.2f})"))
boxes += [dict(sex="females", genotype=g, **box(f.GLA[f.A == i])) for i, g in enumerate(["GG", "GA", "AA"])]

c = load("combined")
b, lo, hi, p = fit(c, "A")
stats.append(dict(group="combined", model="per allele (XWAS)", n=len(c), beta=b, lo=lo, hi=hi, p=p,
                  genotypes="", age=f"{c.Age.mean():.2f} ({c.Age.std():.2f})"))

pd.DataFrame(stats).to_csv("rs2071225_activity_stats.csv", index=False)
pd.DataFrame(boxes).round(3).to_csv("fig1A_boxstats.csv", index=False)
print(pd.DataFrame(stats).to_string(index=False))
print(pd.DataFrame(boxes).round(3).to_string(index=False))
print("\nCheck: males/females/combined beta and P must equal the XWAS .assoc.linear values "
      "(per-allele males = carrier beta / 2).")
