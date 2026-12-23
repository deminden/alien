"""Gene-level views of the mapped terms: biotype restriction, protein-coding share and gene frequency."""

from __future__ import annotations

from collections import Counter
from collections.abc import Collection, Sequence
from dataclasses import replace

import pandas as pd

from ..model import Target, TermRecord, TermSet
from ..schema import GENE_FREQUENCY_COLUMNS

PROTEIN_CODING = "protein_coding"
#: Aspect of the term holding isolated common genes; it is a reference set and exempt from the upper size limit.
COMMON_GENES_ASPECT = "common_genes"


def biotype_map(target: Target) -> dict[str, str]:
    """Ensembl gene ID -> biotype from the target's annotation helper."""
    if target.annotation.empty:
        return {}
    frame = target.annotation.drop_duplicates("ensembl_gene_id")
    return dict(zip(frame["ensembl_gene_id"].astype(str), frame["gene_biotype"].fillna("").astype(str), strict=True))


def restrict_biotypes(terms: TermSet, biotypes: dict[str, str], allowed: Collection[str]) -> TermSet:
    """The same terms holding only genes of the allowed biotypes (genes without a known biotype are dropped)."""
    keep = set(allowed)
    return {
        term_id: replace(record, genes={g for g in record.genes if biotypes.get(g, "") in keep})
        for term_id, record in terms.items()
    }


def isolate_common_genes(terms: TermSet, source_tag: str, share: float) -> TermSet:
    """Move genes found in at least ``share`` of ``source_tag``'s terms out of those terms into one extra term.

    In per-cell-line dependency sets a few hundred pan-essential genes make up nearly half of all memberships; once
    isolated, each line's term holds what distinguishes it, and the common genes stay available as one set.
    """
    own = {t: r for t, r in terms.items() if r.source_tag == source_tag}
    if not own:
        return terms
    counts = Counter(gene for record in own.values() for gene in record.genes)
    common = {gene for gene, n in counts.items() if n >= share * len(own)}
    if not common:
        return terms
    out = {t: replace(r, genes=r.genes - common) if t in own else r for t, r in terms.items()}
    first = own[min(own)]
    label = f"Genes in at least {share:.0%} of {source_tag} terms"
    meta = {
        **first.meta,
        "original_name": label,
        "display_name": label,
        "description": label,
        "external_id": "",
        "external_url": "",
        "pmid": "",
        "aspect": COMMON_GENES_ASPECT,
    }
    term_id = f"{source_tag}__COMMON_GENES"
    out[term_id] = TermRecord(term_id, first.description, meta, set(common), set(), len(common))
    return out


def protein_coding_fraction(genes: Collection[str], biotypes: dict[str, str]) -> float | str:
    if not biotypes:
        return ""
    return round(sum(biotypes.get(g, "") == PROTEIN_CODING for g in genes) / len(genes), 4) if genes else 0.0


def protein_coding_size(genes: Collection[str], biotypes: dict[str, str]) -> int | str:
    """Genes of protein-coding biotype; blank for a namespace without biotypes (symbols)."""
    return sum(biotypes.get(g, "") == PROTEIN_CODING for g in genes) if biotypes else ""


#: Hub genes are the genes with the most terms in a source, this share of its genes.
HUB_SHARE = 0.01


def hub_genes(terms: TermSet) -> dict[str, frozenset[str]]:
    """Per source tag, the top 1% of its genes by number of kept terms; genes tied at the cut are left out."""
    counts: dict[str, Counter[str]] = {}
    for record in terms.values():
        counts.setdefault(record.source_tag, Counter()).update(record.genes)
    hubs = {}
    for tag, genes in counts.items():
        ranked = sorted(genes.values(), reverse=True)
        limit = ranked[int(HUB_SHARE * len(ranked))]
        hubs[tag] = frozenset(gene for gene, n in genes.items() if n > limit)
    return hubs


def hub_fraction(genes: Collection[str], hubs: frozenset[str]) -> float:
    return round(sum(gene in hubs for gene in genes) / len(genes), 4) if genes else 0.0


def gene_frequency(final: dict[str, TermSet], targets: Sequence[Target]) -> pd.DataFrame:
    """Per namespace, gene and source tag: kept terms holding the gene and their share of that source's terms."""
    symbols = {
        t.name: dict(zip(t.annotation["ensembl_gene_id"], t.annotation["gene_symbol"], strict=True))
        for t in targets
        if not t.annotation.empty
    }
    rows = []
    for namespace, terms in final.items():
        per_source = Counter(record.source_tag for record in terms.values())
        counts = Counter((gene, record.source_tag) for record in terms.values() for gene in record.genes)
        totals = Counter(gene for record in terms.values() for gene in record.genes)
        names = symbols.get(namespace, {})
        rows += [
            {
                "target_namespace": namespace,
                "gene": gene,
                "gene_symbol": names.get(gene, gene if namespace == "symbols" else ""),
                "source_tag": tag,
                "n_terms": n,
                "share_of_source_terms": round(n / per_source[tag], 4),
                "n_terms_all_sources": totals[gene],
                "share_of_all_terms": round(totals[gene] / len(terms), 4),
            }
            for (gene, tag), n in counts.items()
        ]
    frame = pd.DataFrame(rows, columns=list(GENE_FREQUENCY_COLUMNS))
    return frame.sort_values(
        ["target_namespace", "n_terms_all_sources", "gene", "source_tag"],
        ascending=[True, False, True, True],
        kind="mergesort",
    ).reset_index(drop=True)
