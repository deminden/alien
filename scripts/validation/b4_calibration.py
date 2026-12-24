"""B4: how often do the bundled lists give "significant" terms when there is nothing to find?

    python b4_calibration.py run --cohort gtex_thyroid|tcga_lung --data DIR --genes FILE --builds DIR --work DIR
                                 --reference FILE [--permutations 200] [--decor N] [--engine rsdeseq2|moderated_t]
    python b4_calibration.py report --work DIR --builds DIR:COHORT ... --out DEST

Sex labels are permuted within strata (GTEx: sequencing centre; TCGA: project) and the contrast of the bundled example
is refitted with its covariates. Expression, and with it the correlation between genes, stays as measured.

``rsdeseq2`` fits DESeq2's model for every permutation and ranks genes by the Wald statistic, as the examples do. Size
factors do not depend on the labels: they are estimated once, on every gene the example used. That first fit, with the
real labels, is compared with the example's DESeq2 table (``--reference``). The permutations fit the measured genes
(``--genes``) only. ``moderated_t`` is a cross-check with another model: limma's moderated t on log2 normalized counts.

rsfgsea tests all four presets at once. The unpermuted labels go through the same steps. Statistics and enrichment
tables are kept per permutation, so an interrupted run continues where it stopped. The report corrects p-values
(Benjamini-Hochberg) within each preset, for all terms and for the representatives of the ``family`` clusters only.
It also takes each shuffle in turn for the real contrast and tests its terms against the other shuffles with
``examples/analysis/label_permutation.py`` (``held_out.tsv``): the share of shuffles with a discovery should be near 5%.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

import alien
from alien.library import read_gene_list
from alien.model import ensembl_stable_id

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples" / "analysis"))
import label_permutation as lp

RSDESEQ2 = os.environ.get("RSDESEQ2_BIN", "rsdeseq2")
RSFGSEA = Path.home() / ".cargo" / "bin" / "rsfgsea"
SEED = 20261223


# ------------------------------------------------------------------------------------------------- cohorts


def gtex_thyroid(data: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(counts by gene and sample, covariates with ``sex`` and ``stratum``) as in the GTEx example."""
    attributes = pd.read_csv(data / "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    subjects = pd.read_csv(data / "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    attributes["SUBJID"] = attributes["SAMPID"].str.extract(r"^(GTEX-[^-]+)-")
    meta = attributes[attributes["SMTSD"] == "Thyroid"].merge(subjects, on="SUBJID")
    reads = data / "GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_reads.parquet"
    import pyarrow.parquet as pq  # noqa: PLC0415

    available = set(pq.read_schema(reads).names)
    columns = ["AGE", "DTHHRDY", "SMRIN", "SMTSISCH", "SMCENTER", "SEX"]
    meta = meta[meta["SAMPID"].isin(available)].drop_duplicates("SAMPID").dropna(subset=columns).set_index("SAMPID")
    counts = pd.read_parquet(reads, columns=["Name", *meta.index])
    counts = counts.set_index("Name") if "Name" in counts else counts  # the file's index metadata may already set it
    design = pd.get_dummies(meta[["AGE", "DTHHRDY", "SMCENTER"]].astype(str), drop_first=True).astype(float)
    design["SMRIN"], design["SMTSISCH"] = meta["SMRIN"].astype(float), meta["SMTSISCH"].astype(float)
    return counts, design.assign(sex=(meta["SEX"].astype(int) == 2).astype(float), stratum=meta["SMCENTER"])


def tcga_lung(data: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """LUAD and LUSC primary tumours with age and project, as in the TCGA example."""
    counts, metas = [], []
    for project in ("LUAD", "LUSC"):
        (sums,) = (data / project).glob(f"*tcga.gene_sums.{project}.G029.gz")
        (meta_path,) = (data / project).glob(f"*tcga.tcga.{project}.MD.gz")
        meta = pd.read_csv(meta_path, sep="\t", low_memory=False).set_index("external_id")
        (qc_path,) = (data / project).glob(f"*tcga.recount_qc.{project}.MD.gz")
        coverage = pd.read_csv(qc_path, sep="\t", low_memory=False).set_index("external_id")[
            "bc_auc.all_reads_all_bases"
        ]
        # The columns the example picks: the first sample-type column and the shortest gender column.
        meta = meta[meta["cgc_sample_sample_type"].astype(str).str.contains("Primary Tumor", case=False)]
        sex = meta["cgc_case_gender"].astype(str).str.lower()
        meta = pd.DataFrame({"sex": sex, "age": meta["gdc_cases.diagnoses.age_at_diagnosis"], "stratum": project})
        meta = meta[meta["sex"].isin(["female", "male"]) & meta["age"].notna()]
        frame = pd.read_csv(sums, sep="\t", comment="#").set_index("gene_id")
        keep = [sample for sample in meta.index if sample in frame]
        counts.append((frame[keep] * (4e7 / coverage[keep])).round())  # recount3's transform_counts
        metas.append(meta.loc[keep])
    meta = pd.concat(metas)
    design = pd.DataFrame({"age": meta["age"].astype(float) / 365.25, "project": (meta["stratum"] == "LUSC") * 1.0})
    return pd.concat(counts, axis=1), design.assign(sex=(meta["sex"] == "female") * 1.0, stratum=meta["stratum"])


COHORTS = {"gtex_thyroid": gtex_thyroid, "tcga_lung": tcga_lung}


def rsdeseq2(*arguments: str) -> None:
    subprocess.run([RSDESEQ2, *arguments], check=True, capture_output=True)


def load_cohort(args: argparse.Namespace, work: Path) -> pd.DataFrame:
    """The design; ``counts.tsv`` (measured genes) and ``size_factors.tsv`` are written once.

    Unexpressed genes are left out of the permutations, as an analysis restricted to measured genes would do. The first
    fit uses every gene with at least 10 reads and is checked against the example's DESeq2 table.
    """
    design = work / "design.tsv"
    if not design.exists():
        counts, meta = COHORTS[args.cohort](args.data)
        counts = counts.round().astype("int64")
        counts = counts[counts.sum(axis=1) >= 10].rename_axis("gene")
        everything = work / "all_counts.tsv"
        counts.to_csv(everything, sep="\t")
        rsdeseq2("size-factors", "--counts", str(everything), "--output", str(work / "size_factors.tsv"))
        write_design(meta.drop(columns=["sex", "stratum"]), meta["sex"].to_numpy(), work / "real_design.tsv")
        wald(everything, work, work / "real_design.tsv", work / "real_all_genes.tsv")
        compare(work / "real_all_genes.tsv", args.reference, work / "agreement.tsv")
        measured = {ensembl_stable_id(gene) for gene in read_gene_list(args.genes)}
        counts.index = counts.index.map(ensembl_stable_id)
        counts = counts[counts.index.isin(measured) & ~counts.index.duplicated()].rename_axis("gene")
        counts.to_csv(work / "counts.tsv", sep="\t")
        everything.unlink()
        meta.to_csv(design, sep="\t")
    return pd.read_csv(design, sep="\t", index_col=0)


def write_design(covariates: pd.DataFrame, label: np.ndarray, path: Path) -> None:
    """Intercept, covariates (continuous ones scaled, which does not change the test) and the label."""
    table = covariates.astype(float)
    spread = table.std(ddof=0)
    many = table.nunique() > 2
    table.loc[:, many] = (table.loc[:, many] - table.loc[:, many].mean()) / spread[many]
    table.insert(0, "Intercept", 1.0)
    table.columns = ["Intercept", *(f"c{i}" for i in range(1, table.shape[1]))]
    table.assign(label=label).rename_axis("sample").to_csv(path, sep="\t")


def wald(counts: Path, work: Path, design: Path, output: Path) -> None:
    factors = str(work / "size_factors.tsv")
    inputs = ["--counts", str(counts), "--design", str(design), "--size-factors", factors]
    rsdeseq2("wald", *inputs, "--coefficient-name", "label", "--output", str(output))


def compare(ours: Path, reference: Path, output: Path) -> None:
    """Our fit of the real contrast against the DESeq2 table of the example."""
    left = pd.read_csv(ours, sep="\t").set_index("gene")
    right = pd.read_csv(reference, sep="\t").set_index("gene_id_versioned")
    both = left.join(right, how="inner", lsuffix="_ours", rsuffix="_deseq2").dropna(subset=["stat_ours", "stat_deseq2"])
    significant = [(both[f"padj_{side}"] < 0.05).fillna(False) for side in ("ours", "deseq2")]
    row = {
        "genes": len(both),
        "genes_deseq2": len(right),
        "stat_pearson": both["stat_ours"].corr(both["stat_deseq2"]),
        "stat_max_difference": (both["stat_ours"] - both["stat_deseq2"]).abs().max(),
        "stat_q99_difference": (both["stat_ours"] - both["stat_deseq2"]).abs().quantile(0.99),
        "significant_ours": int(significant[0].sum()),
        "significant_deseq2": int(significant[1].sum()),
        "significant_both": int((significant[0] & significant[1]).sum()),
    }
    pd.DataFrame([row]).to_csv(output, sep="\t", index=False, lineterminator="\n")
    print("rsdeseq2 against the DESeq2 table of the example:", row, flush=True)


# ------------------------------------------------------------------------------------------------- statistics


def _prior(s2: np.ndarray, df: int) -> tuple[float, float]:
    """limma's fitFDist: prior degrees of freedom and variance from the residual variances."""
    z = np.log(np.maximum(s2, 1e-5 * np.median(s2)))
    e = z - special.digamma(df / 2) + np.log(df / 2)
    excess = e.var(ddof=1) - special.polygamma(1, df / 2)
    if excess <= 0:
        return np.inf, float(np.exp(e.mean()))
    d0 = 2 * optimize.brentq(lambda x: special.polygamma(1, x) - excess, 1e-6, 1e8)
    return d0, float(np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)))


class Contrast:
    """Moderated t statistics of a two-group label, with the covariates projected out once."""

    def __init__(self, expression: pd.DataFrame, covariates: pd.DataFrame) -> None:
        x = np.column_stack([np.ones(len(covariates)), covariates.to_numpy(dtype=float)])
        self.q, r = np.linalg.qr(x)
        self.q = self.q[:, np.abs(np.diag(r)) > 1e-8]
        y = expression.to_numpy(dtype=float).T
        self.y = y - self.q @ (self.q.T @ y)
        self.total, self.genes = (self.y**2).sum(0), expression.index
        self.df = len(covariates) - self.q.shape[1] - 1

    def ranks(self, label: np.ndarray) -> pd.Series:
        s = label - self.q @ (self.q.T @ label)
        norm = float(s @ s)
        beta = s @ self.y / norm
        s2 = (self.total - beta**2 * norm) / self.df
        d0, prior = _prior(s2, self.df)
        moderated = prior if np.isinf(d0) else (d0 * prior + self.df * s2) / (d0 + self.df)
        return pd.Series(beta / np.sqrt(moderated / norm), index=self.genes).sort_values(ascending=False, kind="stable")


class ModeratedT:
    """The cross-check engine, on log2 normalized counts of the same genes."""

    def __init__(self, work: Path, covariates: pd.DataFrame) -> None:
        counts = pd.read_csv(work / "counts.tsv", sep="\t", index_col=0)
        factors = pd.read_csv(work / "size_factors.tsv", sep="\t", index_col=0).iloc[:, 0]
        self.contrast = Contrast(np.log2(counts / factors[counts.columns] + 0.5), covariates)

    def __call__(self, label: np.ndarray) -> pd.DataFrame:
        ranks = self.contrast.ranks(label)
        return pd.DataFrame({"stat": ranks, "pvalue": 2 * stats.t.sf(ranks.abs(), self.contrast.df)})


class Rsdeseq2:
    def __init__(self, work: Path, covariates: pd.DataFrame) -> None:
        self.work, self.covariates = work, covariates

    def __call__(self, label: np.ndarray) -> pd.DataFrame:
        design, output = self.work / "permuted_design.tsv", self.work / "permuted_wald.tsv"
        write_design(self.covariates, label, design)
        wald(self.work / "counts.tsv", self.work, design, output)
        return pd.read_csv(output, sep="\t", index_col="gene")[["stat", "pvalue"]].dropna()


ENGINES = {"rsdeseq2": Rsdeseq2, "moderated_t": ModeratedT}


def permuted(sex: np.ndarray, strata: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    out = sex.copy()
    for stratum in np.unique(strata):
        where = np.flatnonzero(strata == stratum)
        out[where] = rng.permutation(sex[where])
    return out


# ------------------------------------------------------------------------------------------------- commands


def enrich(ranks: pd.Series, gmt: Path, dest: Path, seed: int, extra: list[str]) -> None:
    ranks_path, raw = dest.with_suffix(".rnk"), dest.with_suffix(".part")
    ranks.to_csv(ranks_path, sep="\t", header=False)
    size = ["--minSize", "10", "--maxSize", "500", "--eps", "1e-10", "--seed", str(seed)]
    command = [str(RSFGSEA), "-r", str(ranks_path), "-g", str(gmt), "-o", str(raw), *size, *extra]
    subprocess.run(command, check=True, capture_output=True)
    table = pd.read_csv(raw, sep="\t", usecols=["pathway", "size", "nes", "pval"])
    table.to_parquet(dest.with_suffix(".tmp"), index=False)
    dest.with_suffix(".tmp").replace(dest)
    ranks_path.unlink()
    raw.unlink()


def run(args: argparse.Namespace) -> None:
    cohort = args.work / args.cohort
    cohort.mkdir(parents=True, exist_ok=True)
    design = load_cohort(args, cohort)
    sex, strata = design.pop("sex").to_numpy(), design.pop("stratum").to_numpy()
    print(args.cohort, args.engine, design.shape, "female", int(sex.sum()), flush=True)
    work = cohort / args.engine
    for part in ("stat", "classic", "decor"):
        (work / part).mkdir(parents=True, exist_ok=True)
    gmt = cohort / "all.gmt"
    gmt.write_text("".join(p.read_text() for p in sorted(args.builds.glob("*/gmt/*.gmt"))))
    decor = decor_options(cohort, design, gmt) if args.decor else []
    engine = None
    for i in range(args.permutations + 1):  # 0 is the real label
        saved = work / "stat" / f"{i:04d}.parquet"
        if not saved.exists():
            engine = engine or ENGINES[args.engine](cohort, design)
            label = sex if i == 0 else permuted(sex, strata, np.random.default_rng([SEED, i]))
            engine(label).astype("float32").to_parquet(saved)
        jobs = [("classic", [])] + ([("decor", decor)] if decor and i <= args.decor else [])
        for method, extra in jobs:
            dest = work / method / f"{i:04d}.parquet"
            if not dest.exists():
                ranks = pd.read_parquet(saved)["stat"].sort_values(ascending=False, kind="stable")
                enrich(ranks, gmt, dest, SEED + i, extra)
        if i % 20 == 0:
            print(args.cohort, args.engine, i, flush=True)


def decor_options(cohort: Path, covariates: pd.DataFrame, gmt: Path) -> list[str]:
    """decor needs expression to see which genes move together: log2 counts with the covariates projected out."""
    matrix = cohort / "decor_expression.tsv"
    if not matrix.exists():
        used = {gene for line in gmt.read_text().splitlines() for gene in line.split("\t")[2:]}
        contrast = ModeratedT(cohort, covariates).contrast
        residual = pd.DataFrame(contrast.y.T, index=contrast.genes)
        residual[residual.index.isin(used)].round(4).to_csv(matrix, sep="\t", header=False)
    return ["--method", "decor", "--decor-expression", str(matrix), "--decor-cache", str(cohort / "decor.cache")]


def adjusted(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)[::-1]
    ranks = np.arange(len(p), 0, -1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(p[order] * len(p) / ranks)
    return np.minimum(out, 1)


def tiers(builds: Path) -> dict[tuple[str, str], set[str]]:
    out: dict[tuple[str, str], set[str]] = {}
    for outdir in sorted(path for path in builds.iterdir() if (path / "gmt").is_dir()):
        clusters = alien.load(outdir).representatives("family")
        out[(outdir.name, "full")], out[(outdir.name, "family")] = set(clusters), set(clusters.values())
    return out


KEYS = ["cohort", "engine", "method", "preset", "tier"]


def term_rows(path: Path, members: dict[tuple[str, str], set[str]], labels: dict[str, str]) -> list[dict]:
    table = pd.read_parquet(path).dropna(subset=["pval"]).set_index("pathway")
    rows = []
    for (preset, tier), ids in members.items():
        p = table.loc[table.index.isin(ids), "pval"].to_numpy()
        row = {**labels, "preset": preset, "tier": tier, "run": int(path.stem), "tested": len(p)}
        rows.append({**row, "fdr05": int((adjusted(p) < 0.05).sum()), "p05": float((p < 0.05).mean())})
    return rows


def held_out(work: Path, builds: Path) -> pd.DataFrame:
    """Terms at FDR 0.05 by label permutation, with the real labels and with each shuffle in their place."""
    paths = sorted((work / "stat").glob("*.parquet"))
    fits = pd.concat([pd.read_parquet(path)["stat"].rename(int(path.stem)) for path in paths], axis=1).dropna()
    rows = []
    for gmt in sorted(builds.glob("*/gmt/*.gmt")):
        scores = lp.set_scores(fits, lp.read_sets(gmt), 10, 500)
        shuffles = scores.drop(columns=0)
        found = []
        for run in shuffles.columns[1:]:
            order = ["size", run, *(other for other in shuffles.columns[1:] if other != run)]
            found.append(int((lp.test_sets(shuffles[order])["fdr_permutation"] <= 0.05).sum()))
        real = int((lp.test_sets(scores)["fdr_permutation"] <= 0.05).sum())
        row = {"preset": gmt.parents[1].name, "terms": len(scores), "real_labels": real, "shuffles": len(found)}
        rows.append({**row, "shuffles_with_any": np.mean(np.array(found) > 0), "most_in_one_shuffle": max(found)})
    return pd.DataFrame(rows)


def report(args: argparse.Namespace) -> None:
    args.out.mkdir(parents=True, exist_ok=True)
    rows, genes, agreement, checks = [], [], [], []
    for item in args.builds:
        builds, cohort = item.rsplit(":", 1)
        members = tiers(Path(builds))
        agreement.append(pd.read_csv(args.work / cohort / "agreement.tsv", sep="\t").assign(cohort=cohort))
        checks.append(held_out(args.work / cohort / "rsdeseq2", Path(builds)).assign(cohort=cohort))
        for engine in ENGINES:
            work = args.work / cohort / engine
            for path in sorted((work / "stat").glob("*.parquet")):
                share = float((pd.read_parquet(path)["pvalue"] < 0.05).mean())
                genes.append({"cohort": cohort, "engine": engine, "run": int(path.stem), "p05": share})
            for method in ("classic", "decor"):
                for path in sorted((work / method).glob("*.parquet")):
                    rows += term_rows(path, members, {"cohort": cohort, "engine": engine, "method": method})
    pd.concat(agreement).to_csv(args.out / "rsdeseq2_agreement.tsv", sep="\t", index=False, lineterminator="\n")
    check = pd.concat(checks).round(4)
    check.to_csv(args.out / "held_out.tsv", sep="\t", index=False, lineterminator="\n")
    print(check.to_string(index=False))
    gene_frame = pd.DataFrame(genes)
    null_genes = gene_frame[gene_frame["run"] > 0].groupby(["cohort", "engine"])["p05"]
    quantiles = null_genes.quantile([0.05, 0.5, 0.95]).unstack().add_prefix("null_q")
    per_gene = quantiles.assign(null_mean=null_genes.mean(), permutations=null_genes.size())
    per_gene["real"] = gene_frame[gene_frame["run"] == 0].set_index(["cohort", "engine"])["p05"]
    per_gene.round(4).reset_index().to_csv(args.out / "genes.tsv", sep="\t", index=False, lineterminator="\n")
    print(per_gene.round(4).to_string())
    frame = pd.DataFrame(rows)
    frame.to_csv(args.out / "runs.tsv.gz", sep="\t", index=False)
    null = frame[frame["run"] > 0].assign(share=lambda f: f["fdr05"] / f["tested"], any=lambda f: f["fdr05"] > 0)
    summary = null.groupby(KEYS).agg(
        permutations=("run", "size"),
        tested=("tested", "median"),
        p05_mean=("p05", "mean"),
        runs_with_any=("any", "mean"),
        share_median=("share", "median"),
        share_mean=("share", "mean"),
        share_q95=("share", lambda s: s.quantile(0.95)),
        share_max=("share", "max"),
    )
    real = frame[frame["run"] == 0].set_index(KEYS)
    summary["real_share"] = real["fdr05"] / real["tested"]
    above = null.merge(summary["real_share"].reset_index(), on=KEYS)
    summary["null_at_or_above_real"] = (above["share"] >= above["real_share"]).groupby([above[k] for k in KEYS]).mean()
    summary = summary.round(4).reset_index()
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False, lineterminator="\n")
    print(summary.to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("run")
    one.add_argument("--cohort", choices=list(COHORTS), required=True)
    for name in ("--data", "--genes", "--builds", "--work"):
        one.add_argument(name, type=Path, required=True)
    one.add_argument("--reference", type=Path, required=True, help="DESeq2 table of the bundled example")
    one.add_argument("--engine", choices=list(ENGINES), default="rsdeseq2")
    one.add_argument("--permutations", type=int, default=200)
    one.add_argument("--decor", type=int, default=0, help="permutations that also run with --method decor")
    two = commands.add_parser("report")
    two.add_argument("--work", type=Path, required=True)
    two.add_argument("--builds", nargs="+", required=True, help="BUILDS_DIR:COHORT")
    two.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args) if args.command == "run" else report(args)


if __name__ == "__main__":
    main()
