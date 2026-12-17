"""
STEP 0 (optional, needs internet) - download rs2071225 -> GLA single-tissue eQTL results from GTEx v11.
The output is already provided in data/gtex_rs2071225_GLA_v11.tsv; run this only to regenerate it.

Gene: GLA, ENSG00000102393.15 (GENCODE v47, used by GTEx v11)
Variant: rs2071225 = chrX_101407913_G_A_b38 (effect allele A)
API endpoint: https://gtexportal.org/api/v2/association/dyneqtl (same as the GTEx eQTL Dashboard)
"""
import requests
import pandas as pd

API = "https://gtexportal.org/api/v2"
GENE, VARIANT, DATASET = "ENSG00000102393.15", "chrX_101407913_G_A_b38", "gtex_v11"

tissues = requests.get(f"{API}/dataset/tissueSiteDetail", params={"datasetId": DATASET, "itemsPerPage": 250}).json()["data"]
rows = []
for t in tissues:
    if not (t.get("eqtlSampleSummary") or {}).get("totalCount"):
        continue
    r = requests.get(f"{API}/association/dyneqtl", params={"gencodeId": GENE, "variantId": VARIANT,
                     "tissueSiteDetailId": t["tissueSiteDetailId"], "datasetId": DATASET}).json()
    rows.append(dict(tissue=t["tissueSiteDetailId"], nes=r.get("nes"), p=r.get("pValue"),
                     p_threshold=r.get("pValueThreshold"), maf=r.get("maf"),
                     n=len(r.get("data", [])), se=r.get("error")))
pd.DataFrame(rows).to_csv("data/gtex_rs2071225_GLA_v11.tsv", sep="\t", index=False)
print(f"{len(rows)} tissues written to data/gtex_rs2071225_GLA_v11.tsv")
