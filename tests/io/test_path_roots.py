from __future__ import annotations

from alien.paths import PathRoots


def test_posix_and_windows_paths_become_the_same_portable_text() -> None:
    posix = PathRoots((("config_dir", "/home/u/proj"),))
    windows = PathRoots((("config_dir", "C:\\Users\\u\\proj"),))
    assert posix.text("path: /home/u/proj/inputs/genes.gtf") == "path: ${config_dir}/inputs/genes.gtf"
    assert windows.text("path: C:\\Users\\u\\proj\\inputs\\genes.gtf") == "path: ${config_dir}/inputs/genes.gtf"


def test_only_whole_directory_names_match_and_other_text_is_kept() -> None:
    roots = PathRoots((("source_dir", "/data/src"),))
    assert roots.text("/data/srcx/file and /data/src/a/b.tsv") == "/data/srcx/file and ${source_dir}/a/b.tsv"
    assert roots.walk({"a": ["/data/src/x"], "n": 3}) == {"a": ["${source_dir}/x"], "n": 3}
