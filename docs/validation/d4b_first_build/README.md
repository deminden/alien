# D4b: first-build time

Measured on an Apple-silicon laptop in the foreground (the 0.2.0 review build ran at background priority, which is
where the 19 minutes came from).

**MSigDB RDS parsing (`rdata`).** Parse plus conversion per collection file: C6 (30,747 rows) 2.4 s, H 1.7 s, C2
(640,368 rows) 54 s, C5 (1,375,494 rows) 144 s. A cold `pathways` build reads H, C2 and C5 once (about 3.3 minutes);
later builds read the per-file Parquet cache in seconds. Profiling shows the time is spent in `rdata`'s per-object
Python parser (one call per R string), not in ALIEN. ALIEN already reads only the collection files a source needs.

*Compiled reader.* `pyreadr` (librdata, from conda-forge in a separate miniforge environment) was compared with
`rdata` on every MSigDB 2026.1 file a preset reads: the tables are identical after the same string conversion, and
reading takes H 0.0 s (rdata 0.5 s), C6 0.1 s (2.2 s), C2 1.9 s (49.6 s), C5 4.1 s (109.4 s), 25-27 times faster.
ALIEN now uses pyreadr when it is installed (`pip install "bioalien[fast]"`) and rdata otherwise; a test checks that
both readers agree. A cold pathways build's MSigDB step drops from about 2.7 minutes to about 6 seconds with it.

**Superseded (2026-12-23): ALIEN's own reader.** rdata needs far more memory than time: on Linux it ran out at a 14 GB
limit on C5 (8 GB peak resident on macOS), which killed the nightly builds of every preset that reads C2 or C5. pyreadr
is fast but AGPL-3.0, so it is not made a dependency. `alien.io.rds` streams the one layout MSigDB uses:

| Reader | C2 | C5 | Peak memory, C5 |
|---|---|---|---|
| rdata | 85 s | 195 s | 8.0 GB (macOS); over 14 GB (Linux) |
| pyreadr | 5 s | 9 s | 2.7 GB |
| `alien.io.rds` | 6 s | 10 s | 1.2 GB |

Its tables equal pyreadr's for all 18 RDS files of MSigDB 2026.1. rdata stays as the fallback for other layouts, and the
optional `fast` extra (never released) is gone.

MSigDB's own JSON or SQLite distribution was not evaluated: it would be a second download format, and the faster
reader removes the reason to switch.

**NCBI Gene history.** The 165 MB all-species file was read twice through pandas (about 15 s). It is now streamed
once, keeping human rows only (166,648 of them): 4–5 s, with identical rescue maps. The maps cache stays JSON: it
loads in 0.36 s, so Parquet would not help.
