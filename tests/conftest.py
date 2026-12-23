from __future__ import annotations

import json
import socket
from pathlib import Path
from typing import Any

import pandas as pd
import pytest


@pytest.fixture(autouse=True)
def _block_network(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    """Fail any test that tries to open a real network connection unless it is marked ``network``."""
    if request.node.get_closest_marker("network"):
        return

    original_connect = socket.socket.connect

    def guard(sock: socket.socket, address: object) -> None:
        if sock.family == getattr(socket, "AF_UNIX", None):
            original_connect(sock, address)  # process pools talk over local sockets
            return
        raise RuntimeError("Network access is disabled in the test suite; mark the test with @pytest.mark.network.")

    monkeypatch.setattr(socket.socket, "connect", guard)


MINI_GENES: tuple[tuple[str, str, str, str], ...] = (
    # symbol, stable Ensembl ID, previous symbols, alias symbols
    ("G1", "ENSG00000000101", "OLDG1|PREVDUP", "ALIASG1"),
    ("G2", "ENSG00000000102", "PREVDUP", "SHAREDALIAS"),
    ("G3", "ENSG00000000103", "", "SHAREDALIAS|WRONGALIAS"),
    ("G4", "ENSG00000000104", "", ""),
    ("G5", "ENSG00000000105", "", ""),
    ("G6", "ENSG00000000106", "", ""),
    ("G7", "ENSG00000000107", "", ""),
    ("G8", "ENSG00000000108", "", ""),
)


class MiniWorld:
    """A tiny offline gene world: HGNC table, GTF and helpers to write sources and configs."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.source_dir = root / "sources"
        hgnc = self.source_dir / "hgnc"
        hgnc.mkdir(parents=True)
        rows = ["symbol\tprev_symbol\talias_symbol\tensembl_gene_id"]
        rows += [f"{s}\t{p}\t{a}\t{e}" for s, e, p, a in MINI_GENES]
        (hgnc / "hgnc_complete_set.txt").write_text("\n".join(rows) + "\n", encoding="utf-8")
        withdrawn = "HGNC_ID\tSTATUS\tWITHDRAWN_SYMBOL\tMERGED_INTO_REPORT(S)\nHGNC:900\tEntry Withdrawn\tLOCUS9\t\n"
        (hgnc / "withdrawn.txt").write_text(withdrawn, encoding="utf-8")
        self.gtf = root / "genes.gtf"
        self.gtf.write_text(
            "".join(
                f'chr1\tT\tgene\t{i * 10 + 1}\t{i * 10 + 5}\t.\t+\t.\tgene_id "{e}.1"; gene_name "{s}"; '
                'gene_type "protein_coding";\n'
                for i, (s, e, _, _) in enumerate(MINI_GENES)
            ),
            encoding="utf-8",
        )

    def ensembl(self, symbol: str) -> str:
        return next(e for s, e, _, _ in MINI_GENES if s == symbol)

    def gmt(self, name: str, terms: dict[str, list[str]]) -> Path:
        path = self.root / name
        path.write_text("".join(f"{t}\tdesc\t" + "\t".join(g) + "\n" for t, g in terms.items()), encoding="utf-8")
        return path

    def target(self, name: str, output_genes: list[str] | None = None) -> dict[str, Any]:
        target: dict[str, Any] = {"name": name, "annotation": {"source": "Mini", "version": "1", "path": str(self.gtf)}}
        if output_genes is not None:
            target["output_genes"] = {"ids": [self.ensembl(symbol) for symbol in output_genes]}
        return target

    def config(self, gmt: Path, targets: list[dict[str, Any]] | None = None, **sections: Any) -> dict[str, Any]:
        cfg: dict[str, Any] = {
            "project": {"source_dir": str(self.source_dir), "outdir": str(self.root / "out")},
            "outputs": {"include_symbols": True},
            "sources": [
                {"type": "symbol_gmt", "path": str(gmt), "source_tag": "LOCAL", "family": "biology_process_pathway"}
            ],
            "targets": targets if targets is not None else [self.target("mini")],
            "filtering": {"min_size_default": 2, "max_size_default": 50},
            "ncbi_gene": {"enabled": False},
            "ensembl_archive": {"enabled": False},
        }
        for key, value in sections.items():
            if isinstance(value, dict) and isinstance(cfg.get(key), dict):
                cfg[key] = {**cfg[key], **value}
            else:
                cfg[key] = value
        return cfg


@pytest.fixture
def mini_world(tmp_path: Path) -> MiniWorld:
    return MiniWorld(tmp_path)


def read_tsv(path: Path) -> pd.DataFrame:
    """A table of a build; a table the build left out because it had no rows reads as empty."""
    if not path.exists():
        for root in path.parents:
            manifest = root / "MANIFEST.json"
            if manifest.exists():
                rel = path.relative_to(root).as_posix()
                assert rel in json.loads(manifest.read_text(encoding="utf-8")).get("empty_tables", []), rel
                return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def read_gmt(path: Path) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        result[parts[0]] = parts[2:]
    return result


# ----------------------------------------------------------------------------------------------- fake HTTP


class FakeResponse:
    def __init__(self, url: str, status: int, body: bytes, headers: dict[str, str] | None = None) -> None:
        self.url, self.status_code, self.content = url, status, body
        self.headers = headers or {"ETag": '"fixture"'}

    def __enter__(self) -> FakeResponse:
        return self

    def __exit__(self, *args: object) -> None:
        return None

    def raise_for_status(self) -> None:
        import requests

        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} for {self.url}")

    def iter_content(self, chunk_size: int = 1024) -> Any:
        for start in range(0, len(self.content), chunk_size):
            yield self.content[start : start + chunk_size]

    def json(self) -> Any:
        import json

        return json.loads(self.content.decode("utf-8"))

    @property
    def text(self) -> str:
        return self.content.decode("utf-8")


class FakeServer:
    """Routes URL -> bytes, (status, bytes), an exception, or a callable(json_payload) for POST."""

    def __init__(self) -> None:
        self.routes: dict[str, Any] = {}
        self.calls: list[tuple[str, str, Any]] = []

    def respond(self, method: str, url: str, payload: Any = None) -> FakeResponse:
        self.calls.append((method, url, payload))
        route = self.routes.get(url)
        if route is None:
            return FakeResponse(url, 404, b"not found")
        if isinstance(route, Exception):
            raise route
        if callable(route):
            route = route(payload)
        if isinstance(route, tuple):
            return FakeResponse(url, route[0], route[1])
        if isinstance(route, list | dict):
            import json

            route = json.dumps(route)
        if isinstance(route, str):
            route = route.encode("utf-8")
        return FakeResponse(url, 200, route)

    def urls(self, method: str = "GET") -> list[str]:
        return [url for m, url, _ in self.calls if m == method]


class FakeSession:
    def __init__(self, server: FakeServer) -> None:
        self.server = server
        self.headers: dict[str, str] = {}

    def __enter__(self) -> FakeSession:
        return self

    def __exit__(self, *args: object) -> None:
        return None

    def get(self, url: str, **kwargs: Any) -> FakeResponse:
        return self.server.respond("GET", url)  # Range headers are ignored: the whole body is sent (status 200)

    def post(self, url: str, json: Any = None, **kwargs: Any) -> FakeResponse:
        return self.server.respond("POST", url, json)


@pytest.fixture
def fake_http(monkeypatch: pytest.MonkeyPatch) -> FakeServer:
    from alien.io import http

    server = FakeServer()
    monkeypatch.setattr(http, "SESSION_FACTORY", lambda **kwargs: FakeSession(server))
    return server


# ----------------------------------------------------------------------------------------------- targets


def annotation_frame(rows: list[dict[str, Any]]) -> pd.DataFrame:
    from alien.schema import ANNOTATION_COLUMNS

    defaults = {
        "gencode_version": "v1",
        "ensembl_gene_id_versioned": "",
        "gene_biotype": "protein_coding",
        "seqname": "chr1",
        "start": "1",
        "end": "2",
        "strand": "+",
        "source_gtf": "fixture.gtf",
        "target_id_metadata_source": "annotation_gtf",
        "is_in_output_genes": True,
    }
    return pd.DataFrame([{**defaults, **row} for row in rows], columns=list(ANNOTATION_COLUMNS))


def make_target(name: str, rows: list[dict[str, Any]], output_ids: set[str] | None = None) -> Any:
    from alien.model import GeneIdList, Target
    from alien.resources.output_genes import empty_gene_id_list

    annotation = annotation_frame(rows)
    ids = frozenset(annotation["ensembl_gene_id"])
    output = empty_gene_id_list()
    if output_ids is not None:
        table = pd.DataFrame(
            {
                "input_gene_id": sorted(output_ids),
                "ensembl_gene_id": sorted(output_ids),
                "gene_symbol": "",
                "id_type": "ensembl_stable",
            }
        )
        output = GeneIdList(frozenset(output_ids), table, "ensembl_stable")
    return Target(name, annotation, "Fixture v1", Path("fixture.gtf"), output, empty_gene_id_list(), ids, ids)


def membership(
    term_id: str, gene: str, ensembl: str = "", source_tag: str = "REACTOME", family: str = "biology_process_pathway"
) -> dict[str, str]:
    return {
        "term_id": term_id,
        "original_name": term_id,
        "display_name": term_id,
        "description": "",
        "source": "test",
        "source_tag": source_tag,
        "collection": "C2",
        "subcollection": "",
        "family": family,
        "aspect": "pathway",
        "db_version": "",
        "source_url": "",
        "source_license_note": "",
        "gene_symbol": gene,
        "gene_ensembl_from_source": ensembl,
        "metadata_json": "{}",
    }


def hgnc_maps(rows: list[tuple[str, str, str, str]]) -> Any:
    """rows: (symbol, previous symbols, alias symbols, Ensembl ID)."""
    from alien.resources.hgnc import build_hgnc_maps

    return build_hgnc_maps(
        pd.DataFrame([{"symbol": s, "prev_symbol": p, "alias_symbol": a, "ensembl_gene_id": e} for s, p, a, e in rows])
    )


@pytest.fixture(autouse=True)
def _reset_alien_logger() -> Any:
    """cli.main configures the 'alien' logger; restore it so caplog keeps working in later tests."""
    import logging

    logger = logging.getLogger("alien")
    handlers, level, propagate = list(logger.handlers), logger.level, logger.propagate
    yield
    logger.handlers, logger.level, logger.propagate = handlers, level, propagate


# ----------------------------------------------------------------------------------------------- tiny fixtures


def write_hgnc(source: Path) -> Path:
    hgnc = source / "hgnc"
    hgnc.mkdir(parents=True)
    pd.DataFrame(
        {
            "symbol": ["TP53", "GENE2", "GENE3", "MATRIXONLY", "DUP", "FILL"],
            "prev_symbol": ["", "", "", "", "", ""],
            "alias_symbol": ["", "", "", "", "", ""],
            "ensembl_gene_id": ["ENSG00000141510", "ENSG000002", "ENSG000003", "ENSG00000999999", "", ""],
        }
    ).to_csv(hgnc / "hgnc_complete_set.txt", sep="\t", index=False)
    (hgnc / "withdrawn.txt").write_text("HGNC_ID\tSTATUS\tWITHDRAWN_SYMBOL\tMERGED_INTO_REPORT(S)\n", encoding="utf-8")
    return source


def write_source_table(path: Path) -> Path:
    pd.DataFrame(
        {
            "gs_name": ["REACTOME_TERM", "REACTOME_TERM"],
            "gs_description": ["desc", "desc"],
            "gene_symbol": ["TP53", "GENE2"],
            "ensembl_gene": ["ENSG00000141510.18", "ENSG000002.1"],
        }
    ).to_csv(path, sep="\t", index=False)
    return path


def write_tiny_gtf(path: Path) -> Path:
    path.write_text(
        'chr1\tALIEN\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG00000141510.18"; gene_name "TP53"; gene_type "protein_coding";\n'
        'chr1\tALIEN\tgene\t20\t30\t.\t+\t.\tgene_id "ENSG000002.1"; gene_name "GENE2"; gene_type "protein_coding";\n'
        'chr1\tALIEN\tgene\t40\t50\t.\t+\t.\tgene_id "ENSG000003.1"; gene_name "GENE3"; gene_type "protein_coding";\n',
        encoding="utf-8",
    )
    return path


@pytest.fixture
def hgnc_dir(tmp_path: Path) -> Path:
    """A source_dir holding a tiny HGNC complete set (TP53, GENE2, GENE3, ...)."""
    return write_hgnc(tmp_path / "sources")


@pytest.fixture
def tiny_gtf(tmp_path: Path) -> Path:
    return write_tiny_gtf(tmp_path / "genes.gtf")


@pytest.fixture
def tiny_gmt(tmp_path: Path) -> Path:
    path = tmp_path / "tiny.gmt"
    path.write_text("SYMBOL_TERM\tdesc\tTP53\tGENE2\tGENE3\n", encoding="utf-8")
    return path


@pytest.fixture
def base_config(hgnc_dir: Path, tiny_gtf: Path, tiny_gmt: Path) -> dict[str, Any]:
    """An offline build config over the tiny fixtures."""
    return {
        "project": {"source_dir": str(hgnc_dir)},
        "sources": [{"type": "symbol_gmt", "path": str(tiny_gmt), "source_tag": "LOCAL"}],
        "targets": [{"name": "tiny", "annotation": {"source": "Tiny", "path": str(tiny_gtf)}}],
        "filtering": {"min_size_default": 1},
        "ncbi_gene": {"enabled": False},
        "ensembl_archive": {"enabled": False},
    }


# ----------------------------------------------------------------------------------------------- DisGeNET

#: (CUI, name, type, MeSH classes) of an invented DisGeNET release.
DISGENET_DISEASES: tuple[tuple[str, str, str, tuple[str, ...]], ...] = (
    ("C0000001", "Alpha Disease, Familial", "disease", ("C10", "C16")),
    ("C0000002", "Beta sign", "phenotype", ()),
    ("C0000003", "Gamma Diseases", "group", ("C04",)),
    ("C0000004", "Delta mouse disease", "disease", ()),
)
#: (CUI, NCBI Gene ID, score, evidence index, evidence level, {source: PubMed IDs}) per pair.
DISGENET_PAIRS: tuple[tuple[str, int, float, float | None, str | None, dict[str, tuple[int | None, ...]]], ...] = (
    ("C0000001", 1, 0.9, 1.0, "definitive", {"CTD_human": (11, 12), "BEFREE": (12, 13)}),
    ("C0000001", 2, 0.3, 0.9, None, {"UNIPROT": (None,)}),
    ("C0000001", 10, 0.1, 0.5, None, {"BEFREE": (14, 15)}),
    ("C0000001", 9, 0.1, 0.5, None, {"BEFREE": (14, 15)}),
    ("C0000001", 3, 0.1, 1.0, None, {"BEFREE": (16,)}),
    ("C0000001", 4, 0.02, None, None, {"HPO": (None,), "GWASCAT": (17,)}),
    ("C0000002", 1, 0.1, None, None, {"HPO": (None,)}),
    ("C0000002", 2, 0.02, 0.123456789, None, {"LHGDN": (18,), "HPO": (None,)}),
    ("C0000003", 5, 0.4, 1.0, None, {"CTD_human": (19,)}),
    ("C0000003", 6, 0.4, 1.0, None, {"RGD": (20,), "MGD": (21,)}),
    ("C0000004", 6, 0.2, 1.0, None, {"MGD": (22,)}),
)


def write_disgenet_db(path: Path) -> Path:
    """A SQLite file with the tables and columns of DisGeNET's release and invented content."""
    import sqlite3
    from contextlib import closing

    genes = sorted({pair[1] for pair in DISGENET_PAIRS})
    classes = sorted({c for *_, mesh in DISGENET_DISEASES for c in mesh})
    nid = {cui: i for i, (cui, *_) in enumerate(DISGENET_DISEASES, start=1)}
    rows = [
        (nid[cui], genes.index(gene) + 1, source, pmid, score, level, index)
        for cui, gene, score, index, level, support in DISGENET_PAIRS
        for source, pmids in support.items()
        for pmid in pmids
    ]
    with closing(sqlite3.connect(path)) as db:
        db.executescript(
            "CREATE TABLE diseaseAttributes (diseaseNID, diseaseId, diseaseName, type);"
            "CREATE TABLE geneAttributes (geneNID, geneId, geneName);"
            "CREATE TABLE diseaseClass (diseaseClassNID, vocabulary, diseaseClass, diseaseClassName);"
            "CREATE TABLE disease2class (diseaseNID, diseaseClassNID);"
            "CREATE TABLE geneDiseaseNetwork (diseaseNID, geneNID, source, pmid, score, EL, EI);"
        )
        db.executemany(
            "INSERT INTO diseaseAttributes VALUES (?,?,?,?)", [(nid[c], c, n, t) for c, n, t, _ in DISGENET_DISEASES]
        )
        db.executemany("INSERT INTO geneAttributes VALUES (?,?,?)", [(i, g, f"S{g}") for i, g in enumerate(genes, 1)])
        db.executemany(
            "INSERT INTO diseaseClass VALUES (?,'MSH',?,?)", [(i, c, c) for i, c in enumerate(classes, start=1)]
        )
        db.executemany(
            "INSERT INTO disease2class VALUES (?,?)",
            [(nid[cui], classes.index(c) + 1) for cui, _, _, mesh in DISGENET_DISEASES for c in mesh],
        )
        db.executemany("INSERT INTO geneDiseaseNetwork VALUES (?,?,?,?,?,?,?)", rows)
        db.commit()
    return path


@pytest.fixture
def disgenet_db(tmp_path: Path) -> Path:
    return write_disgenet_db(tmp_path / "disgenet.db")
