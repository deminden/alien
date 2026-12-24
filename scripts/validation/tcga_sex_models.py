"""Does the immune difference between female and male lung tumours survive adjustment?

    python tcga_sex_models.py --data DIR --gmt PATHWAYS_GMT --work DIR --out DEST [--permutations 200] [--jobs 4]

One sample per patient, and only patients with smoking history, stage and tumour nuclei recorded, so that the models
differ in their covariates and not in their patients. Labels are shuffled within project and smoking group.

Fixed before the results were seen: the main test is the core immune score (genes in at least 20 pathways named for
immune processes) in the model ``smoking_stage_purity``, two-sided. The other rows support it.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples" / "analysis"))
import label_permutation as lp

IMMUNE = "IMMUN|LYMPHOCYTE|T_CELL|B_CELL|LEUKOCYTE|ANTIGEN|INTERFERON|CYTOKINE|INFLAMM"
HALLMARKS = ("INTERFERON_GAMMA_RESPONSE", "ALLOGRAFT_REJECTION", "INFLAMMATORY_RESPONSE")
SMOKING, STAGE, PURITY = (
    "xml_tobacco_smoking_history",
    "xml_stage_event_pathologic_stage",
    "cgc_slide_percent_tumor_nuclei",
)
MODELS = {
    "project_age": (("LUAD", "LUSC"), ()),
    "smoking_stage": (("LUAD", "LUSC"), ("smoking", "stage")),
    "smoking_stage_purity": (("LUAD", "LUSC"), ("smoking", "stage", "purity")),
    "luad_full": (("LUAD",), ("smoking", "stage", "purity")),
    "lusc_full": (("LUSC",), ("smoking", "stage", "purity")),
}


def load(data: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """recount3 counts scaled as in the example, and the covariates, one sample per patient."""
    counts, metas = [], []
    for project in ("LUAD", "LUSC"):
        (sums,) = (data / project).glob(f"*tcga.gene_sums.{project}.G029.gz")
        (meta_path,) = (data / project).glob(f"*tcga.tcga.{project}.MD.gz")
        (qc_path,) = (data / project).glob(f"*tcga.recount_qc.{project}.MD.gz")
        raw = pd.read_csv(meta_path, sep="\t", low_memory=False).set_index("external_id")
        coverage = pd.read_csv(qc_path, sep="\t", low_memory=False).set_index("external_id")[
            "bc_auc.all_reads_all_bases"
        ]
        raw = raw[raw["cgc_sample_sample_type"].astype(str).str.contains("Primary Tumor", case=False)]
        meta = pd.DataFrame(
            {
                "patient": raw["gdc_cases.submitter_id"],
                "ffpe": raw["gdc_cases.samples.is_ffpe"].astype(str).str.lower() == "true",
                "sex": raw["cgc_case_gender"].astype(str).str.lower(),
                "age": raw["gdc_cases.diagnoses.age_at_diagnosis"].astype(float) / 365.25,
                "smoking": raw[SMOKING],
                "stage": raw[STAGE].astype(str).str.extract(r"^Stage (IV|I{1,3})", expand=False),
                "purity": raw[PURITY].astype(float),
                "project": project,
            }
        )
        meta = meta[meta["sex"].isin(["female", "male"])].dropna()
        frame = pd.read_csv(sums, sep="\t", comment="#").set_index("gene_id")
        meta["reads"] = frame.reindex(columns=meta.index).sum()
        meta = meta.sort_values(["patient", "ffpe", "reads"], ascending=[True, True, False]).drop_duplicates("patient")
        counts.append((frame[meta.index] * (4e7 / coverage[meta.index])).round().astype("int64"))
        metas.append(meta)
    return pd.concat(counts, axis=1), pd.concat(metas)


def prepare(counts: pd.DataFrame, meta: pd.DataFrame, extra: tuple[str, ...], work: Path, rsdeseq2: str) -> None:
    """Inputs of ``label_permutation.py`` for one model; genes need a mean normalized count of at least 10."""
    work.mkdir(parents=True, exist_ok=True)
    design = pd.DataFrame({"Intercept": 1.0, "age": meta["age"]}, index=meta.index)
    if "purity" in extra:
        design["purity"] = meta["purity"]
    for column in design.columns[1:]:
        design[column] = (design[column] - design[column].mean()) / design[column].std()
    factors = [name for name in ("project", "smoking", "stage") if name in extra or name == "project"]
    dummies = pd.get_dummies(meta[factors].astype(str), drop_first=True).astype(float)
    design = design.join(dummies).assign(label=(meta["sex"] == "female").astype(float))
    design.columns = ["Intercept", *(f"c{i}" for i in range(1, design.shape[1] - 1)), "label"]
    design.to_csv(work / "design.tsv", sep="\t", index_label="sample")
    strata = meta["project"] + "_" + meta["smoking"].astype(str)
    strata.rename("stratum").to_csv(work / "strata.tsv", sep="\t", index_label="sample")
    counts = counts.loc[counts[meta.index].sum(axis=1) >= 10, meta.index]
    counts.to_csv(work / "all.tsv", sep="\t", index_label="gene")
    factor_path = work / "size_factors.tsv"
    command = [rsdeseq2, "size-factors", "--counts", str(work / "all.tsv"), "--output", str(factor_path)]
    subprocess.run(command, check=True, capture_output=True)
    size = pd.read_csv(factor_path, sep="\t", index_col=0).iloc[:, 0]
    counts[(counts / size[counts.columns]).mean(axis=1) >= 10].to_csv(work / "counts.tsv", sep="\t", index_label="gene")
    (work / "all.tsv").unlink()


def immune_sets(gmt: Path) -> dict[str, list[str]]:
    sets = lp.read_sets(gmt)
    named = {name for name in sets if pd.Series([name]).str.contains(IMMUNE).iloc[0]}
    count = Counter(gene for name in named for gene in set(sets[name]))
    out = {"core_immune": [gene for gene, n in count.items() if n >= 20], "all_immune": list(count)}
    return out | {name.lower(): sets[f"MSIGDB_H__HALLMARK_{name}"] for name in HALLMARKS}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    for name in ("--data", "--gmt", "--work", "--out"):
        parser.add_argument(name, type=Path, required=True)
    parser.add_argument("--permutations", type=int, default=200)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--rsdeseq2", default="rsdeseq2")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    counts, meta = load(args.data)
    groups = meta.groupby(["project", "sex"])
    balance = groups[["age", "purity"]].mean().assign(patients=groups.size())
    balance["never_smoked"] = groups["smoking"].agg(lambda codes: (codes == 1).mean())
    balance["stage_i"] = groups["stage"].agg(lambda stages: (stages == "I").mean())
    balance.round(3).to_csv(args.out / "patients.tsv", sep="\t", lineterminator="\n")
    print(balance.round(3).to_string(), flush=True)
    rows = []
    for model, (projects, extra) in MODELS.items():
        work, chosen = args.work / model, meta[meta["project"].isin(projects)]
        if not (work / "counts.tsv").exists():
            prepare(counts, chosen, extra, work, args.rsdeseq2)
        inputs = [arg for name in ("counts", "design", "strata") for arg in (f"--{name}", str(work / f"{name}.tsv"))]
        inputs += ["--size-factors", str(work / "size_factors.tsv"), "--work", str(work / "fits"), "--out", "unused"]
        run = [*inputs, "--gmt", str(args.gmt), "--permutations", str(args.permutations), "--jobs", str(args.jobs)]
        fits = lp.fit_all(lp.parser().parse_args([*run, "--rsdeseq2", args.rsdeseq2]))
        scores = lp.set_scores(fits, immune_sets(args.gmt), 1, 10**6)
        effect = scores.drop(columns="size").div(np.sqrt(scores["size"]), axis=0)
        table = lp.test_sets(scores).drop(columns="fdr_permutation")
        table["mean_score"], table["null_sd"] = effect[0], effect.drop(columns=0).std(axis=1)
        table = table.assign(model=model, patients=len(chosen), women=int((chosen["sex"] == "female").sum()))
        rows.append(table.rename_axis("score").reset_index())
        print(rows[-1].round(3).to_string(index=False), flush=True)
    order = ["model", "patients", "women", "score", "size", "mean_score", "null_sd", "z", "p_permutation"]
    pd.concat(rows)[order].round(4).to_csv(args.out / "immune.tsv", sep="\t", index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
