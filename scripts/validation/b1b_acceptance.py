"""B1b: does a disease_phenotype build contain the diseases people look for, and what would each alternative fix?

    python b1b_acceptance.py BUILD_DIR DEST [--acceptance tests/fixtures/disease_acceptance.yml]

Writes ``acceptance.tsv`` (per disease: kept terms, or why every matching term was removed, with sizes) and
``alternatives.tsv`` (how many diseases each size rule would keep). Alternatives are simulated on the term manifest:
a term removed only as too large counts as kept when the rule allows its size (redundancy is not re-run).
"""

from __future__ import annotations

import argparse
import re
from collections.abc import Callable
from pathlib import Path

import pandas as pd
import yaml

ACCEPTANCE = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "disease_acceptance.yml"


def normalize(name: str) -> str:
    text = re.sub(r"[^a-z0-9]+", " ", name.replace("_", " ").lower()).strip()
    return re.sub(r"^hp ", "", text)


def load_acceptance(path: Path) -> dict[str, tuple[str, list[re.Pattern[str]]]]:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    return {
        disease: (area, [re.compile(f"^(?:{p})$") for p in patterns])
        for area, diseases in data.items()
        for disease, patterns in diseases.items()
    }


def matching_terms(manifest: pd.DataFrame, patterns: list[re.Pattern[str]]) -> pd.DataFrame:
    names = manifest["original_name"].map(normalize)
    return manifest[names.map(lambda n: any(p.match(n) for p in patterns))]


Rule = Callable[[pd.Series], bool]


def _rules() -> dict[str, Rule]:
    def too_large_under(limit: int, tags: set[str] | None = None) -> Rule:
        def rule(row: pd.Series) -> bool:
            if row["kept"] == "True":
                return True
            if row["removed_reason"] != "too_large":
                return False
            return int(row["size_after_mapping"]) <= limit and (tags is None or row["source_tag"] not in tags)

        return rule

    return {
        "current (500)": too_large_under(500),
        "cap 1000": too_large_under(1000),
        "cap 2000": too_large_under(2000),
        "cap 2000 except DisGeNET": too_large_under(2000, {"DISGENET"}),
        "no cap (separate broad GMT)": too_large_under(10**9),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("build", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--acceptance", type=Path, default=ACCEPTANCE)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.build / "metadata/term_manifest.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    namespace = next(n for n in manifest["target_namespace"].unique() if n != "symbols")
    manifest = manifest[(manifest["target_namespace"] == namespace) & (manifest["family"] == "disease_phenotype")]
    rows, alternatives = [], {name: 0 for name in _rules()}
    for disease, (area, patterns) in load_acceptance(args.acceptance).items():
        terms = matching_terms(manifest, patterns)
        kept = terms[terms["kept"] == "True"]
        removed = terms[terms["kept"] != "True"]
        rows.append(
            {
                "area": area,
                "disease": disease,
                "accepted": not kept.empty,
                "kept_terms": "; ".join(
                    f"{t.source_tag}:{t.original_name} ({t.size_after_mapping})" for t in kept.itertuples()
                ),
                "removed_terms": "; ".join(
                    f"{t.source_tag}:{t.original_name} ({t.size_after_mapping}, {t.removed_reason})"
                    for t in removed.itertuples()
                ),
            }
        )
        for name, rule in _rules().items():
            alternatives[name] += bool(len(terms)) and bool(terms.apply(rule, axis=1).any())
    table = pd.DataFrame(rows)
    table.to_csv(args.dest / "acceptance.tsv", sep="\t", index=False)
    alt = pd.DataFrame(
        {"rule": list(alternatives), "diseases_with_a_term": list(alternatives.values()), "of": len(table)}
    )
    alt.to_csv(args.dest / "alternatives.tsv", sep="\t", index=False)
    print(f"{int(table['accepted'].sum())} of {len(table)} diseases have a kept term")
    print(table.loc[~table["accepted"], ["disease", "removed_terms"]].to_string(index=False, max_colwidth=150))
    print(alt.to_string(index=False))


if __name__ == "__main__":
    main()
