#!/usr/bin/env python3
"""End-to-end build benchmark on a synthetic library: time and peak memory at each pipeline stage.

Writes a synthetic gene world (HGNC table, GTF, canonical membership TSV with N memberships) to a temporary
directory, builds it offline, and reports the wall time between the pipeline's stage log messages with the peak
resident memory reached by the end of each stage.

Usage: python benchmarks/end_to_end_benchmark.py --memberships 5000000 [--genes 20000] [--seed 1]
"""

from __future__ import annotations

import argparse
import logging
import resource
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from alien import build


def _peak_gb() -> float:
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (1024**3 if sys.platform == "darwin" else 1024**2)


class StageClock(logging.Handler):
    """Records (message, seconds since the previous stage message, peak RSS) for each INFO record."""

    def __init__(self) -> None:
        super().__init__(logging.INFO)
        self.start = self.last = time.perf_counter()
        self.rows: list[tuple[str, float, float]] = []

    def emit(self, record: logging.LogRecord) -> None:
        now = time.perf_counter()
        self.rows.append((record.getMessage()[:70], now - self.last, _peak_gb()))
        self.last = now


def write_world(root: Path, n_memberships: int, n_genes: int, seed: int) -> Path:
    rng = np.random.default_rng(seed)
    genes = [(f"GENE{i}", f"ENSG{i:011d}") for i in range(n_genes)]
    hgnc = root / "sources" / "hgnc"
    hgnc.mkdir(parents=True)
    rows = ["symbol\tprev_symbol\talias_symbol\tensembl_gene_id", *(f"{s}\t\t\t{e}" for s, e in genes)]
    (hgnc / "hgnc_complete_set.txt").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (hgnc / "withdrawn.txt").write_text("HGNC_ID\tSTATUS\tWITHDRAWN_SYMBOL\tMERGED_INTO_REPORT(S)\n", encoding="utf-8")
    gtf = root / "genes.gtf"
    gtf.write_text(
        "".join(
            f'chr1\tB\tgene\t{i * 10 + 1}\t{i * 10 + 5}\t.\t+\t.\tgene_id "{e}.1"; gene_name "{s}"; '
            'gene_type "protein_coding";\n'
            for i, (s, e) in enumerate(genes)
        ),
        encoding="utf-8",
    )
    popularity = 1.0 / np.arange(1, n_genes + 1) ** 0.8
    popularity /= popularity.sum()
    sizes = np.clip(rng.lognormal(mean=3.6, sigma=0.9, size=n_memberships // 10).astype(int), 5, 800)
    sizes = sizes[: int(np.searchsorted(np.cumsum(sizes), n_memberships)) + 1]  # about n memberships in all
    lines = ["term_id\tgene_symbol\tsource_tag\tfamily\tsource"]
    for term, size in enumerate(sizes):
        members = rng.choice(n_genes, size=min(size, n_genes), replace=False, p=popularity)
        lines += [f"SYN__T{term}\t{genes[g][0]}\tSYN\tbiology_process_pathway\tSynthetic" for g in members]
    canonical = root / "canonical.tsv"
    canonical.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return gtf


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--memberships", type=int, default=5_000_000)
    parser.add_argument("--genes", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        started = time.perf_counter()
        gtf = write_world(root, args.memberships, args.genes, args.seed)
        print(f"synthetic world written in {time.perf_counter() - started:.1f} s")
        clock = StageClock()
        logger = logging.getLogger("alien")
        logger.setLevel(logging.INFO)
        logger.addHandler(clock)
        config = {
            "project": {"source_dir": str(root / "sources"), "outdir": str(root / "out")},
            "sources": [{"type": "canonical_tsv", "path": str(root / "canonical.tsv")}],
            "targets": [{"name": "synthetic", "annotation": {"source": "Synthetic", "version": "1", "path": str(gtf)}}],
            "ncbi_gene": {"enabled": False},
            "ensembl_archive": {"enabled": False},
            "runtime": {"workers": args.workers},
        }
        result = build(config=config)
        total = time.perf_counter() - clock.start
    print(f"{result.n_source_memberships:,} memberships, {result.n_source_terms:,} terms; build {total:.1f} s")
    print(f"{'stage (log message that ends it)':72} {'s':>7} {'peak GB':>8}")
    for message, seconds, peak in clock.rows:
        print(f"{message:72} {seconds:7.1f} {peak:8.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
