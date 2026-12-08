"""B3: what each curated exclusion removes from the bundled presets, per rule and per pattern.

Reads `metadata/removed_terms_size_filter.tsv.gz` of each preset build (first target namespace) and writes:

- `excluded_terms.tsv`: every term removed by an exclusion rule or the broad-disease patterns, with the rule and the
  first pattern that matches its name;
- `patterns.tsv`: per rule and pattern, how many terms it removes (0 means the pattern is dead on these builds);
- `pathogen_terms.tsv`: the pathogen rule's matches with the matched word, for review of false positives.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from alien.config import defaults

BROAD = "broad_disease_regex"
REASONS = {"excluded_term", "broad_disease_term"}


def removed(builds: list[Path]) -> pd.DataFrame:
    frames = []
    for build in builds:
        frame = pd.read_csv(build / "metadata/removed_terms_size_filter.tsv.gz", sep="\t", dtype=str).fillna("")
        if frame.empty:
            continue
        frame = frame[frame["target_namespace"] == frame["target_namespace"].iloc[0]]
        frames.append(frame[frame["reason"].isin(REASONS)].assign(preset=build.name))
    out = pd.concat(frames, ignore_index=True)
    out.loc[out["reason"] == "broad_disease_term", "exclusion_rule"] = BROAD
    return out


def rule_patterns() -> dict[str, list[str]]:
    rules = {name: list(rule.get("patterns", [])) for name, rule in defaults.load("exclude_terms").items()}
    rules[BROAD] = defaults.load("broad_disease_regex")
    return rules


def _names(name: str) -> list[str]:
    return [name, name.replace("_", " ")]


def first_match(name: str, patterns: list[str]) -> str:
    for pattern in patterns:
        if any(re.search(pattern, n, re.IGNORECASE) for n in _names(name)):
            return pattern
    return ""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("builds", type=Path, nargs="+")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    terms = removed(args.builds)
    rules = rule_patterns()
    terms["pattern"] = [
        first_match(n, rules.get(r, [])) for n, r in zip(terms["original_name"], terms["exclusion_rule"], strict=True)
    ]
    columns = ["preset", "exclusion_rule", "pattern", "source_tag", "term_id", "original_name", "original_size_symbols"]
    terms = terms[columns].sort_values(["exclusion_rule", "source_tag", "original_name"])
    terms.to_csv(args.out / "excluded_terms.tsv", sep="\t", index=False)
    counts = terms.groupby(["exclusion_rule", "pattern"]).size()
    rows = [(rule, pattern, int(counts.get((rule, pattern), 0))) for rule, pats in rules.items() for pattern in pats]
    table = pd.DataFrame(rows, columns=["rule", "pattern", "n_terms"])
    table.to_csv(args.out / "patterns.tsv", sep="\t", index=False)
    pathogen = terms[terms["exclusion_rule"] == "pathogen_specific_pathways"].copy()
    regex = re.compile(rules["pathogen_specific_pathways"][0], re.IGNORECASE)
    pathogen["word"] = [
        m.group(1) if (m := regex.search(n.replace("_", " "))) else "" for n in pathogen["original_name"]
    ]
    pathogen[["source_tag", "word", "original_name"]].to_csv(args.out / "pathogen_terms.tsv", sep="\t", index=False)
    print(terms.groupby(["preset", "exclusion_rule"]).size().to_string())
    print("dead patterns:", int((table["n_terms"] == 0).sum()), "of", len(table))
    print(table[table["n_terms"] == 0].to_string(index=False))


if __name__ == "__main__":
    main()
