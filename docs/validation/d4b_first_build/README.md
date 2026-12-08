# D4b: first-build time

Measured on an Apple-silicon laptop in the foreground (the 0.2.0 review build ran at background priority, which is
where the 19 minutes came from).

**MSigDB RDS parsing (`rdata`).** Parse plus conversion per collection file: C6 (30,747 rows) 2.4 s, H 1.7 s, C2
(640,368 rows) 54 s, C5 (1,375,494 rows) 144 s. A cold `pathways` build reads H, C2 and C5 once (about 3.3 minutes);
later builds read the per-file Parquet cache in seconds. Profiling shows the time is spent in `rdata`'s per-object
Python parser (one call per R string), not in ALIEN. ALIEN already reads only the collection files a source needs.

*Not done:* comparing a compiled reader (such as `pyreadr`) or MSigDB's own JSON/SQLite distribution term by term.
It would add a runtime dependency or a second download format; installing a candidate reader was not possible in
this environment, so the comparison is left for the author. A progress message per collection file is logged.

**NCBI Gene history.** The 165 MB all-species file was read twice through pandas (about 15 s). It is now streamed
once, keeping human rows only (166,648 of them): 4–5 s, with identical rescue maps. The maps cache stays JSON: it
loads in 0.36 s, so Parquet would not help.
