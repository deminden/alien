"""``build()`` and ``fetch()``: the ordered stages of an ALIEN build, nothing else."""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, TypedDict, Unpack

import pandas as pd
import yaml

from .cache import LOCK_FILE_NAME, LockFile, ResourceCache
from .config import AlienConfig, ConfigInput, is_preset_name, preset_path, read_layer, validate_layers
from .diagnostics import collect, warn
from .dryrun import dry_run_plan
from .errors import ResourceError
from .filtering import filter_namespaces
from .filtering.genes import biotype_map, isolate_common_genes, restrict_biotypes
from .filtering.term_set import TermList, load_term_list
from .io.atomic import atomic_write_json, atomic_write_text
from .io.gmt import write_gmt
from .io.tables import write_table
from .mapping import MappingResult, map_namespaces, problematic_source_ids, target_context
from .mapping.project import Memberships
from .model import Target, TermSet
from .outputs import StagedOutput, drop_empty_tables, output_lock, prune_to_mode, write_manifest
from .paths import PathRoots
from .reports import provenance, qc, report_md
from .reports.formats import write_formats
from .reports.tables import BuildData, report_tables
from .resources.annotation import write_target_annotation
from .resources.ensembl_archive import build_archive_resolver
from .resources.gene_ids import ENSEMBL_GTF, prepare_all_targets
from .resources.hgnc import build_hgnc_maps, load_hgnc_table, load_withdrawn_symbols
from .resources.ncbi import load_ncbi_maps
from .resources.term_annotation import annotate_terms
from .schema import OUTPUT_SCHEMA_VERSION
from .sources import check_term_id_collisions, load_source_memberships
from .version import __version__

LOGGER = logging.getLogger("alien")


class BuildOptions(TypedDict, total=False):
    """Keyword options of :func:`build`; each overrides the matching config value."""

    outdir: str | Path | None
    source_dir: str | Path | None
    workers: int | None
    output_mode: str | None
    overrides: Sequence[ConfigInput] | None
    dry_run: bool
    force: bool
    force_download: bool
    offline: bool
    frozen: bool
    lock: str | Path | None
    terms_from: str | Path | None


@dataclass(frozen=True, eq=False)
class BuildResult:
    outdir: Path
    namespaces: tuple[str, ...]
    n_source_memberships: int
    n_source_terms: int
    warnings: tuple[str, ...]
    plan: tuple[str, ...] = ()
    gmt_paths: dict[str, Path] = field(default_factory=dict)
    manifest_path: Path | None = None
    term_counts: dict[str, int] = field(default_factory=dict)
    mapping_summary: pd.DataFrame | None = None


def resolve_build_config(
    config: ConfigInput | AlienConfig | None = None, **options: Unpack[BuildOptions]
) -> AlienConfig:
    """Validate the layered config: config or preset, overrides, then explicit options."""
    layers: list[dict[str, Any]] = []
    if isinstance(config, AlienConfig):
        layers.append(config.model_dump(mode="json", exclude_none=True))
    elif isinstance(config, str) and is_preset_name(config):
        layers.append(read_layer(preset_path(config), resolve_relative_paths=False))
    elif config is not None:
        layers.append(read_layer(config))
    layers.extend(read_layer(override) for override in options.get("overrides") or [])
    explicit: dict[str, Any] = {}
    for key, section, name in (("source_dir", "project", "source_dir"), ("outdir", "project", "outdir")):
        if (value := options.get(key)) is not None:
            explicit.setdefault(section, {})[name] = str(value)
    if (workers := options.get("workers")) is not None:
        explicit.setdefault("runtime", {})["workers"] = workers
    if (mode := options.get("output_mode")) is not None:
        explicit.setdefault("outputs", {})["mode"] = str(mode).strip().lower()
    if (terms_from := options.get("terms_from")) is not None:
        explicit["filtering"] = {"term_set": str(terms_from)}
    layers.append(explicit)
    return validate_layers(layers)


def effective_config_text(config: AlienConfig, *, keep_outdir: bool = False) -> str:
    """The effective config as YAML; project.outdir is omitted by default because the file lives inside it."""
    data = config.model_dump(mode="json", exclude_none=True)
    if not keep_outdir:
        data["project"].pop("outdir", None)
    return yaml.safe_dump(data, sort_keys=False)


def config_dir(config: ConfigInput | AlienConfig | None) -> Path:
    """The directory relative paths of a config refer to: the config file's, else the working directory."""
    if isinstance(config, str | Path) and not (isinstance(config, str) and is_preset_name(config)):
        return Path(config).absolute().parent
    return Path.cwd()


def default_lock_path(config: ConfigInput | AlienConfig | None) -> Path:
    if isinstance(config, str | Path) and not (isinstance(config, str) and is_preset_name(config)):
        return Path(config).resolve().parent / LOCK_FILE_NAME
    return Path.cwd() / LOCK_FILE_NAME


def make_cache(config: AlienConfig, source: ConfigInput | AlienConfig | None, options: BuildOptions) -> ResourceCache:
    frozen = bool(options.get("frozen"))
    lock_option = options.get("lock")
    lock_path = Path(lock_option) if lock_option is not None else default_lock_path(source)
    if frozen and not lock_path.exists():
        raise ResourceError(f"--frozen needs a lock file; {lock_path} does not exist. Run `alien fetch` first.")
    lock = LockFile.load(lock_path) if (frozen or lock_option is not None) else LockFile(path=lock_path)
    return ResourceCache(
        root=config.project.source_dir,
        force=bool(options.get("force_download")),
        offline=bool(options.get("offline")),
        frozen=frozen,
        lock=lock,
    )


def _staged_build(model: AlienConfig, config_root: Path, cache: ResourceCache, *, force: bool) -> BuildResult:
    """Run the build into a staging directory and swap it into place; on failure keep diagnostics under failed/."""
    staged = StagedOutput(model.project.outdir, force=force)
    try:
        with collect() as warnings:
            roots = PathRoots.of({"source_dir": model.project.source_dir, "config_dir": config_root})
            result = _run(model, staged.staging, staged.failed_dir / "metadata", cache, warnings, roots)
        prune_to_mode(staged.staging, model.outputs.mode)
        empty = drop_empty_tables(staged.staging)
        write_manifest(
            staged.staging,
            mode=model.outputs.mode,
            alien_version=__version__,
            schema_version=OUTPUT_SCHEMA_VERSION,
            source_revision=provenance.development_version(provenance.git_describe()),
            empty_tables=empty,
        )
        staged.commit()
    except Exception:
        LOGGER.error("Build failed; diagnostics kept under %s", staged.fail())
        raise
    except BaseException:
        staged.discard()
        raise
    return result


def build(config: ConfigInput | AlienConfig | None = None, **options: Unpack[BuildOptions]) -> BuildResult:
    """Build audited GMTs for ``config`` (a preset name, YAML path, dict or AlienConfig)."""
    model = resolve_build_config(config, **options)
    if options.get("dry_run"):
        plan = dry_run_plan(model)
        for line in plan:
            LOGGER.info("%s", line)
        return BuildResult(model.project.outdir, tuple(model.namespaces()), 0, 0, (), tuple(plan))
    cache = make_cache(model, config, options)
    with output_lock(model.project.outdir):
        result = _staged_build(model, config_dir(config), cache, force=bool(options.get("force")))
    if options.get("lock") is not None and not cache.frozen:
        cache.lock.save()  # an explicit --lock on an unfrozen build is updated with what the build used
    outdir = model.project.outdir
    gmt_paths = {name: outdir / "gmt" / f"{name}.gmt" for name in result.namespaces}
    return BuildResult(
        outdir=outdir,
        namespaces=result.namespaces,
        n_source_memberships=result.n_source_memberships,
        n_source_terms=result.n_source_terms,
        warnings=result.warnings,
        gmt_paths={name: path for name, path in gmt_paths.items() if path.exists()},
        manifest_path=outdir / "MANIFEST.json",
        term_counts=result.term_counts,
        mapping_summary=result.mapping_summary,
    )


def _withdrawn(model: AlienConfig, cache: ResourceCache) -> frozenset[str]:
    return load_withdrawn_symbols(cache, model.hgnc) if model.gene_mapping.withdrawn_symbol_guard else frozenset()


def _term_list(model: AlienConfig, cache: ResourceCache) -> TermList | None:
    path = model.filtering.term_set
    return load_term_list(path, cache) if path is not None else None


def fetch(config: ConfigInput | AlienConfig | None = None, **options: Unpack[BuildOptions]) -> Path:
    """Download everything ``config`` needs, then write or update the lock file. Returns the lock path."""
    model = resolve_build_config(config, **options)
    cache = make_cache(model, config, {**options, "frozen": False, "offline": False})
    if cache.lock.path is not None and cache.lock.path.exists():
        cache.lock = LockFile.load(cache.lock.path)
    _term_list(model, cache)
    memberships = load_source_memberships(model, cache)
    annotate_terms(memberships, model, cache)
    hgnc = build_hgnc_maps(load_hgnc_table(cache, model.hgnc), _withdrawn(model, cache))
    ncbi = load_ncbi_maps(model.ncbi_gene, cache)
    targets = prepare_all_targets(model, cache, hgnc, ncbi)
    resolver = build_archive_resolver(model.ensembl_archive, cache)
    if resolver is not None:
        members = Memberships(memberships)
        for target in (t for t in targets if t.kind == ENSEMBL_GTF):
            known = target_context(target, model, hgnc, ncbi, resolver).known_ids
            resolver.prefetch(problematic_source_ids(members, known), target.name)
    cache.lock.save()
    assert cache.lock.path is not None
    LOGGER.info("Wrote %s with %d pinned resources", cache.lock.path, len(cache.lock.resources))
    return cache.lock.path


def _gene_level_filters(model: AlienConfig, targets: Sequence[Target], mapping: MappingResult) -> dict[str, TermSet]:
    """Biotype restriction and common-gene isolation on the target namespaces, before the size filters.

    The mapped terms themselves are left as they are, so mapping reports still describe mapping alone.
    """
    out = dict(mapping.terms)
    for target in targets:
        terms = out[target.name]
        if model.filtering.gene_biotypes:
            terms = restrict_biotypes(terms, biotype_map(target), model.filtering.gene_biotypes)
        for tag, share in sorted(model.filtering.isolate_common_genes.items()):
            terms = isolate_common_genes(terms, tag, share)
        out[target.name] = terms
    return out


def _run(
    model: AlienConfig,
    outdir: Path,
    report_dir: Path,
    cache: ResourceCache,
    warnings: list[str],
    roots: PathRoots | None = None,
) -> BuildResult:
    """The build stages; ``warnings`` is the active collector (see ``alien.diagnostics``). Paths under ``roots`` are
    written as ``${root}/relative``."""
    roots = roots or PathRoots()
    metadata = outdir / "metadata"
    effective = roots.text(effective_config_text(model))
    atomic_write_text(metadata / "effective_config.yml", effective)
    LOGGER.info("Starting ALIEN build (%d worker process(es)); sources cached in %s", model.runtime.workers, cache.root)

    term_list = _term_list(model, cache)
    memberships = load_source_memberships(model, cache)
    LOGGER.info("Loaded %d memberships across %d terms", len(memberships), memberships["term_id"].nunique())
    memberships = check_term_id_collisions(memberships, model.term_id_collisions.action, metadata, report_dir, warnings)

    LOGGER.info("Loading mapping resources")
    hgnc_table = load_hgnc_table(cache, model.hgnc)
    hgnc, ncbi = build_hgnc_maps(hgnc_table, _withdrawn(model, cache)), load_ncbi_maps(model.ncbi_gene, cache)
    targets = prepare_all_targets(model, cache, hgnc, ncbi)
    for target in targets:
        write_target_annotation(target, metadata / f"gene_mapping_{target.name}.tsv.gz", roots.frame)
    if model.outputs.copy_resources:
        write_table(hgnc_table, metadata / "gene_symbol_master.tsv.gz")

    LOGGER.info("Projecting gene sets to configured namespaces")
    resolver = build_archive_resolver(model.ensembl_archive, cache)
    mapping = map_namespaces(memberships, model, targets, hgnc=hgnc, ncbi=ncbi, resolver=resolver)
    qc.log_archive_audit(mapping.archive_audit, model.ensembl_archive.unresolved_print_limit)

    annotations = annotate_terms(memberships, model, cache)
    annotations.apply(mapping.terms)
    gene_filtered = _gene_level_filters(model, targets, mapping)
    LOGGER.info("Applying size and redundancy filters")
    filtered = filter_namespaces(gene_filtered, model, model.runtime.workers, term_list)
    for namespace, terms in filtered.filtered.items():
        write_gmt(terms, outdir / "gmt" / f"{namespace}.gmt", model.outputs.gmt_description)
        if not terms:
            warn("Empty output for namespace %s.", namespace)

    LOGGER.info("Writing metadata and QC reports")
    reports = report_tables(BuildData(memberships, targets, mapping, gene_filtered, filtered, annotations), model)
    for name, (frame, columns) in reports.items():
        write_table(roots.frame(frame), outdir / name, columns)
    clusters = reports["metadata/term_clusters.tsv.gz"][0]
    write_formats(outdir, filtered.filtered, targets, clusters, model.outputs)
    atomic_write_json(
        outdir / "qc" / "collection_summary.json", reports["qc/collection_summary.tsv"][0].to_dict("records")
    )
    atomic_write_text(outdir / "qc" / "warnings.txt", "".join(f"{warning}\n" for warning in warnings))
    record = {**roots.walk(provenance.build_provenance(model, targets, cache, warnings, effective))}
    record["path_roots"] = roots.record()
    atomic_write_json(metadata / "source_provenance.json", record)
    atomic_write_json(metadata / LOCK_FILE_NAME, cache.used_lock().to_dict())
    frames = {name: frame for name, (frame, _columns) in reports.items()}
    atomic_write_text(outdir / "qc" / "report.md", report_md.render(frames, record, warnings))
    LOGGER.info("Done. Wrote ALIEN build outputs.")
    return BuildResult(
        outdir=outdir,
        namespaces=tuple(filtered.filtered),
        n_source_memberships=len(memberships),
        n_source_terms=int(memberships["term_id"].nunique()),
        warnings=tuple(warnings),
        term_counts={namespace: len(terms) for namespace, terms in filtered.filtered.items()},
        mapping_summary=reports["qc/mapping_summary.tsv"][0],
    )
