"""
STEP 2 (run anywhere: Verily, laptop) - draw Figure 1 from aggregate data only.

Inputs (data/):
  fig1A_boxstats.csv              from step 1 (cluster)
  rs2071225_activity_stats.csv    from step 1 (cluster) - P values printed on panel A
  gtex_rs2071225_GLA_v11.tsv      from step 0 (GTEx v11)
Outputs: Figure1.pdf (vector, for submission), Figure1.png, Figure1.tiff

Panel A: alpha-Gal A activity by rs2071225 genotype, males and females.
Panel B: effect of the rs2071225 A allele on GLA expression (NES, 95% CI = NES +/- 1.96 SE), whole blood + brain.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ---------------- settings ----------------
BRAIN = "all"   # "all" = all 13 GTEx brain regions + pooled diamond; or a list, e.g.
# BRAIN = ["Brain_Substantia_nigra", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
#          "Brain_Anterior_cingulate_cortex_BA24", "Brain_Caudate_basal_ganglia"]   # (no pooled diamond)
BLUE, LIGHT, INK = "#257de0", "#dbe9fb", "#191919"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False})

box = pd.read_csv("data/fig1A_boxstats.csv")
st = pd.read_csv("data/rs2071225_activity_stats.csv").set_index("group")
gtex = pd.read_csv("data/gtex_rs2071225_GLA_v11.tsv", sep="\t")

def p_label(p):
    if p >= 0.001:
        return f"P = {p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return f"P = {m} × 10$^{{{int(e)}}}$"

NAMES = {"Whole_Blood": "Whole blood", "Brain_Substantia_nigra": "Substantia nigra", "Brain_Cortex": "Cortex",
         "Brain_Frontal_Cortex_BA9": "Frontal cortex (BA9)", "Brain_Anterior_cingulate_cortex_BA24": "Anterior cingulate cortex (BA24)",
         "Brain_Caudate_basal_ganglia": "Caudate", "Brain_Hippocampus": "Hippocampus", "Brain_Putamen_basal_ganglia": "Putamen",
         "Brain_Nucleus_accumbens_basal_ganglia": "Nucleus accumbens", "Brain_Hypothalamus": "Hypothalamus",
         "Brain_Cerebellum": "Cerebellum", "Brain_Spinal_cord_cervical_c-1": "Spinal cord (C1)", "Brain_Amygdala": "Amygdala",
         "Brain_Cerebellar_Hemisphere": "Cerebellar hemisphere"}

fig = plt.figure(figsize=(7.2, 3.6))   # 18 cm wide (Annals full width)

# ---------------- Panel A: activity by genotype ----------------
axes = [fig.add_axes([0.08, 0.2, 0.15, 0.66])]
axes.append(fig.add_axes([0.26, 0.2, 0.21, 0.66], sharey=axes[0]))
for ax, sex, grp in zip(axes, ["males", "females"], ["males", "females"]):
    rows = box[box.sex == sex]
    stats = [dict(label=f"{r.genotype}\n(n={r.n})", whislo=r.whislo, q1=r.q1, med=r.med, q3=r.q3, whishi=r.whishi)
             for r in rows.itertuples()]
    bp = ax.bxp(stats, showfliers=False, widths=0.55, patch_artist=True,
                medianprops=dict(color=BLUE, linewidth=2), boxprops=dict(linewidth=0.8),
                whiskerprops=dict(linewidth=0.8), capprops=dict(linewidth=0.8))
    for patch, g in zip(bp["boxes"], rows.genotype):
        patch.set_facecolor(LIGHT if "A" in g else "white")      # shade A-allele carriers
    ax.set_title(sex.capitalize(), fontsize=9)
    ax.text(0.5, 0.98, p_label(st.loc[grp, "p"]), transform=ax.transAxes, ha="center", va="top", fontsize=7.5)
    ax.tick_params(labelsize=7.5)
axes[0].set_ylabel("α-Gal A activity (µmol/L/h)")
axes[0].set_ylim(0, 8.5)
plt.setp(axes[1].get_yticklabels(), visible=False)
fig.text(0.275, 0.04, "rs2071225 genotype", ha="center", fontsize=8)

# ---------------- Panel B: GTEx eQTL ----------------
axB = fig.add_axes([0.745, 0.2, 0.235, 0.66])
brain = gtex[gtex.tissue.str.startswith("Brain")] if BRAIN == "all" else gtex[gtex.tissue.isin(BRAIN)]
brain = brain.sort_values("nes")
rows = pd.concat([gtex[gtex.tissue == "Whole_Blood"], brain])
y = np.arange(len(rows))[::-1] + (1 if BRAIN == "all" else 0)
axB.errorbar(rows.nes, y, xerr=1.96 * rows.se, fmt="o", color=INK, markersize=3.5, elinewidth=1, capsize=0)
labels, ticks = [NAMES.get(t, t) for t in rows.tissue], list(y)
if BRAIN == "all":   # fixed-effects summary across all brain regions
    w = 1 / brain.se ** 2
    pooled, pooled_se = (w * brain.nes).sum() / w.sum(), 1 / np.sqrt(w.sum())
    axB.errorbar(pooled, 0, xerr=1.96 * pooled_se, fmt="D", color=BLUE, markersize=5, capsize=0)
    labels.append("Brain, pooled"); ticks.append(0)
    print(f"Brain pooled NES {pooled:.3f} ({pooled - 1.96 * pooled_se:.3f} to {pooled + 1.96 * pooled_se:.3f})")
axB.set_yticks(ticks); axB.set_yticklabels(labels, fontsize=7)
axB.axhline(y[0] - 0.5, color="#bbbbbb", linewidth=0.6)              # line between blood and brain
axB.axvline(0, color="grey", linestyle="--", linewidth=0.7)
axB.set_xlim(-1, 0.5); axB.set_xticks([-1, -0.5, 0, 0.5]); axB.tick_params(axis="x", labelsize=7.5)
axB.set_xlabel("Effect of A allele on $\\it{GLA}$ expression\n(NES, 95% CI)", fontsize=8)
axB.set_title("GTEx v11", fontsize=9)

fig.text(0.005, 0.95, "A", fontsize=13, fontweight="bold")
fig.text(0.51, 0.95, "B", fontsize=13, fontweight="bold")
fig.savefig("Figure1.pdf"); fig.savefig("Figure1.png", dpi=300); fig.savefig("Figure1.tiff", dpi=300)
print("Saved Figure1.pdf / .png / .tiff")
