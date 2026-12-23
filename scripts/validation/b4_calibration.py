"""B4: how often do the bundled lists give "significant" terms when there is nothing to find?

    python b4_calibration.py run --cohort gtex_thyroid|tcga_lung --data DIR --genes FILE --builds DIR --work DIR
                                 [--permutations 200] [--decor N]
    python b4_calibration.py report --work DIR --builds DIR:COHORT ... --out DEST

Sex labels are permuted within strata (GTEx: sequencing centre; TCGA: project) and the contrast of the bundled example
is refitted with its covariates. Expression, and with it the correlation between genes, stays as measured. Genes are
ranked by a moderated t statistic on log2 normalized counts (limma's model without voom weights; DESeq2 would take
days), and rsfgsea tests all four presets at once. The unpermuted labels go through the same steps for comparison.
Every permutation writes one file, so an interrupted run continues where it stopped. The report corrects p-values
(Benjamini-Hochberg) within each preset, for all terms and for the representatives of the ``family`` clusters only.
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

import alien
from alien.library import read_gene_list
from alien.model import ensembl_stable_id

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
    age = "tcga.gdc_cases.diagnoses.age_at_diagnosis".removeprefix("tcga.")
    counts, metas = [], []
    for project in ("LUAD", "LUSC"):
        (sums,) = (data / project).glob(f"*tcga.gene_sums.{project}.G029.gz")
        (meta_path,) = (data / project).glob(f"*tcga.tcga.{project}.MD.gz")
        meta = pd.read_csv(meta_path, sep="\t", low_memory=False).set_index("external_id")
        meta = meta[meta["gdc_cases.samples.sample_type"].astype(str).str.contains("Primary Tumor")]
        meta = pd.DataFrame({"sex": meta["gdc_cases.demographic.gender"], "age": meta[age], "stratum": project})
        meta = meta[meta["sex"].isin(["female", "male"]) & meta["age"].notna()]
        frame = pd.read_csv(sums, sep="\t", comment="#").set_index("gene_id")
        keep = [sample for sample in meta.index if sample in frame]
        counts.append(frame[keep])
        metas.append(meta.loc[keep])
    meta = pd.concat(metas)
    design = pd.DataFrame({"age": meta["age"].astype(float) / 365.25, "project": (meta["stratum"] == "LUSC") * 1.0})
    return pd.concat(counts, axis=1), design.assign(sex=(meta["sex"] == "female") * 1.0, stratum=meta["stratum"])


COHORTS = {"gtex_thyroid": gtex_thyroid, "tcga_lung": tcga_lung}


def size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2's median-of-ratios size factors, over the genes seen in every sample."""
    logs = np.log(counts[(counts > 0).all(axis=1)])
    return np.exp(logs.sub(logs.mean(axis=1), axis=0).median())


def load_cohort(name: str, data: Path, genes: Path, work: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """log2 normalized counts of the measured genes, and the design; cached.

    Unexpressed genes are left out: with a pseudocount their values follow the size factor alone, so thousands of them
    would move together and make every set of expressed genes look enriched.
    """
    expression, design = work / "log_counts.parquet", work / "design.tsv"
    if not expression.exists():
        counts, meta = COHORTS[name](data)
        measured = {ensembl_stable_id(gene) for gene in read_gene_list(genes)}
        counts.index = counts.index.map(ensembl_stable_id)
        counts = counts[counts.index.isin(measured) & ~counts.index.duplicated()]
        np.log2(counts / size_factors(counts) + 0.5).astype("float32").to_parquet(expression)
        meta.to_csv(design, sep="\t")
    return pd.read_parquet(expression), pd.read_csv(design, sep="\t", index_col=0)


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
    work = args.work / args.cohort
    (work / "classic").mkdir(parents=True, exist_ok=True)
    gmt = work / "all.gmt"
    gmt.write_text("".join(p.read_text() for p in sorted(args.builds.glob("*/gmt/*.gmt"))))
    expression, design = load_cohort(args.cohort, args.data, args.genes, work)
    sex, strata = design.pop("sex").to_numpy(), design.pop("stratum").to_numpy()
    contrast = Contrast(expression, design)
    print(args.cohort, expression.shape, "female", int(sex.sum()), "residual df", contrast.df, flush=True)
    decor: list[str] = []
    if args.decor:
        (work / "decor").mkdir(exist_ok=True)
        used = {gene for line in gmt.read_text().splitlines() for gene in line.split("\t")[2:]}
        matrix = work / "decor_expression.tsv"
        if not matrix.exists():
            residual = pd.DataFrame(contrast.y.T, index=contrast.genes)
            residual[residual.index.isin(used)].round(4).to_csv(matrix, sep="\t", header=False)
        decor = ["--method", "decor", "--decor-expression", str(matrix), "--decor-cache", str(work / "decor.cache")]
    for i in range(args.permutations + 1):  # 0 is the real label
        label = sex if i == 0 else permuted(sex, strata, np.random.default_rng([SEED, i]))
        jobs = [("classic", [])] + ([("decor", decor)] if i <= args.decor and decor else [])
        for method, extra in jobs:
            dest = work / method / f"{i:04d}.parquet"
            if not dest.exists():
                ranks = contrast.ranks(label)
                enrich(ranks, gmt, dest, SEED + i, extra)
                limit = stats.t.isf(0.025, contrast.df)
                (work / f"genes_{i:04d}.txt").write_text(f"{i}\t{(ranks.abs() > limit).mean():.5f}\n")
        if i % 20 == 0:
            print(args.cohort, i, flush=True)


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


def report(args: argparse.Namespace) -> None:
    args.out.mkdir(parents=True, exist_ok=True)
    rows, genes = [], []
    for item in args.builds:
        builds, cohort = item.rsplit(":", 1)
        members = tiers(Path(builds))
        for method in ("classic", "decor"):
            for path in sorted((args.work / cohort / method).glob("*.parquet")):
                table = pd.read_parquet(path).dropna(subset=["pval"]).set_index("pathway")
                for (preset, tier), ids in members.items():
                    p = table.loc[table.index.isin(ids), "pval"].to_numpy()
                    significant = int((adjusted(p) < 0.05).sum())
                    row = {"cohort": cohort, "method": method, "preset": preset, "tier": tier, "run": int(path.stem)}
                    rows.append({**row, "tested": len(p), "fdr05": significant, "p05": float((p < 0.05).mean())})
        texts = [path.read_text() for path in sorted((args.work / cohort).glob("genes_*.txt"))]
        share = pd.Series([float(text.split("\t")[1]) for text in texts])
        quantiles = share[1:].quantile([0.05, 0.5, 0.95]).round(4).tolist()
        print(cohort, "genes with p < 0.05: real", share[0], "null mean", round(share[1:].mean(), 4), quantiles)
        genes.append({"cohort": cohort, "real": share[0], "null_mean": round(share[1:].mean(), 5)})
        genes[-1] |= dict(zip(("null_q05", "null_median", "null_q95"), quantiles, strict=True))
    pd.DataFrame(genes).to_csv(args.out / "genes.tsv", sep="\t", index=False, lineterminator="\n")
    frame = pd.DataFrame(rows)
    frame.to_csv(args.out / "runs.tsv.gz", sep="\t", index=False)
    keys = ["cohort", "method", "preset", "tier"]
    null = frame[frame["run"] > 0].assign(share=lambda f: f["fdr05"] / f["tested"], any=lambda f: f["fdr05"] > 0)
    summary = null.groupby(keys).agg(
        permutations=("run", "size"),
        tested=("tested", "median"),
        p05_mean=("p05", "mean"),
        p05_q95=("p05", lambda s: s.quantile(0.95)),
        runs_with_any=("any", "mean"),
        share_median=("share", "median"),
        share_mean=("share", "mean"),
        share_q95=("share", lambda s: s.quantile(0.95)),
        share_max=("share", "max"),
    )
    real = frame[frame["run"] == 0].set_index(keys)
    summary["real_share"] = real["fdr05"] / real["tested"]
    above = null.merge(summary["real_share"].reset_index(), on=keys)
    summary["null_runs_at_or_above_real"] = (
        (above["share"] >= above["real_share"]).groupby([above[k] for k in keys]).mean()
    )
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
