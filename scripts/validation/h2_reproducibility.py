"""H2: do two cohorts agree more when they share a term list and a measured universe?

    python h2_reproducibility.py --gtex-ranks FILE --tcga-ranks FILE --gtex-genes FILE --tcga-genes FILE
                                 --gtex-builds DIR --tcga-builds DIR --work DIR --out DEST

The same contrast (female against male) in GTEx thyroid and TCGA lung, ranked by the DESeq2 statistic of the bundled
examples. Compared per preset: normalized enrichment scores of the terms both cohorts tested, with every ranked gene and
with the genes measured in both cohorts only (``--*-genes``), for all terms and for ``family`` representatives.
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import pandas as pd
from b4_calibration import RSFGSEA, tiers

from alien.library import read_gene_list
from alien.model import ensembl_stable_id


def enrich(ranks: pd.Series, gmt: Path, dest: Path) -> pd.Series:
    rank_file = dest.with_suffix(".rnk")
    ranks.to_csv(rank_file, sep="\t", header=False)
    size = ["--minSize", "10", "--maxSize", "500", "--seed", "1"]
    command = [str(RSFGSEA), "-r", str(rank_file), "-g", str(gmt), "-o", str(dest), *size]
    subprocess.run(command, check=True, capture_output=True)
    return pd.read_csv(dest, sep="\t").set_index("pathway")["nes"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    for cohort in ("gtex", "tcga"):
        for part in ("ranks", "genes", "builds"):
            parser.add_argument(f"--{cohort}-{part}", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = vars(parser.parse_args())
    args["work"].mkdir(parents=True, exist_ok=True)
    args["out"].mkdir(parents=True, exist_ok=True)
    genes = {c: {ensembl_stable_id(g) for g in read_gene_list(args[f"{c}_genes"])} for c in ("gtex", "tcga")}
    scores: dict[tuple[str, str], pd.Series] = {}
    for cohort in ("gtex", "tcga"):
        gmt = args["work"] / f"{cohort}.gmt"
        gmt.write_text("".join(p.read_text() for p in sorted(args[f"{cohort}_builds"].glob("*/gmt/*.gmt"))))
        ranks = pd.read_csv(args[f"{cohort}_ranks"], sep="\t", header=None, index_col=0)[1]
        measured = ranks[ranks.index.isin(genes["gtex"] & genes["tcga"])]
        for universe, used in (("all ranked genes", ranks), ("measured in both", measured)):
            scores[(cohort, universe)] = enrich(used, gmt, args["work"] / f"{cohort}_{universe.replace(' ', '_')}.tsv")
    rows = []
    for universe in ("all ranked genes", "measured in both"):
        a, b = scores[("gtex", universe)].dropna(), scores[("tcga", universe)].dropna()
        for (preset, tier), ids in tiers(args["gtex_builds"]).items():
            left, right = a[a.index.isin(ids)], b[b.index.isin(ids)]
            both = sorted(set(left.index) & set(right.index))
            x, y = left[both], right[both]
            rows.append(
                {
                    "universe": universe,
                    "preset": preset,
                    "tier": tier,
                    "terms": len(both),
                    "tested_in_one_only": len(set(left.index) ^ set(right.index)),
                    "spearman": round(x.corr(y, method="spearman"), 3),
                    "same_direction": round(float(((x > 0) == (y > 0)).mean()), 3),
                }
            )
    frame = pd.DataFrame(rows)
    frame.to_csv(args["out"] / "agreement.tsv", sep="\t", index=False, lineterminator="\n")
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
