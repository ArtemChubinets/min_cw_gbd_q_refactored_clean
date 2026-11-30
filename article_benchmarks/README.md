# Article benchmark artifacts

These artifacts support the experiments in the [article repository](https://github.com/ArtemChubinets/min_cw_GBD_Fq/tree/8512394). The results are historical measurements, not a promise that a new run attains the same times. The three campaigns use different inputs, stopping policies and timing boundaries.

## Verify and regenerate the results

Run from the repository root with Python 3.10 or later. No Sage, compiler, external code, network access or writes to the data are needed:

```sh
python article_benchmarks/verify.py
python article_benchmarks/verify.py --section binary --json
python article_benchmarks/verify.py --section nonbinary --json
python article_benchmarks/verify.py --section deepbkz --json
```

The default output checks the whole archive. `--json` writes regenerated aggregates to stdout, including weights, threshold and exact-hit counts, timing distributions and matched timings where applicable. In the binary output, a paired speedup is **reference time / candidate time on the same input**, not a ratio of averages. In DeepBKZ, a paired difference is **Direct-CS minus ACM 994**; wins are listed as `[Direct-CS, ACM 994, ties]`. A threshold hit is not necessarily a hit of the full-code minimum.

The verifier checks the planned keys, input hashes, and all archived binary and nonbinary codeword weights and span memberships. It also verifies binary exact-weight agreement and C/Python word/counter parity, validates shortening witnesses in the nonbinary series, and checks DeepBKZ basis hashes, recorded rank/row-space flags, first-witness ordering and pair completeness. The DeepBKZ archive does not contain reduced bases, so the verifier cannot recompute their rank or row space; it checks the checks recorded by the worker. Agreement of archived exact oracles is not an independent proof of minimality, and verifying results does not retime any method.

## What is archived

Data are UTF-8 JSON or gzip-compressed JSON Lines. The compressed files contain observations only, not executables or bundled dependency code.

| Campaign | Data and scope | Timing / interpretation |
| --- | --- | --- |
| Binary direct sweep | `binary-plan.json`, `binary-codes.jsonl.gz`, `binary-runs.jsonl.gz`: 264 independently generated full-rank GF(2) bases (`n=1280`, `k=15…25`, 24 each), and 37,488 observations. `alpha` is encoded as an integer percent: 70, 75, 80, 90, 100, 110, 120; `T=500,1000,2000,5000`. Both exact methods operate on the full code. | 24 concurrent workers, no BKZ. Each budget is a separate call on the same seeded stream. Nanosecond wall and process CPU fields exclude input generation, loading libraries and output verification; ACM includes the CLI overhead and child CPU. All 264 exact weights agree; tied exact codewords may differ. |
| Nonbinary fixed-s | `nonbinary-plan.json`, `nonbinary-codes.json`, `nonbinary-fixed-s.jsonl.gz`, `nonbinary-bz.jsonl.gz`: systematic `[320,8]` codes for `q=3,4,5,7`, three seeds per field, 12 repeats. Direct-CS: both stop modes, all six alphas `0.65, 0.70, 0.75, 0.80, 0.90, 1.00`, `T=1000`, fixed `s=3,4,4,5` respectively. The 144 BZ records are the actual full-code baseline on the matched matrix hashes, not inferred from a summary; 120 completed exactly and 24 timed out. | Timings in seconds, under concurrent Linux/WSL load. Direct-CS includes sampling, shortening and enumeration; BZ includes the full call with a 900 s deadline. The validated timeout incumbent is an upper bound, not a certificate. Deterministic BZ repeats measure timing, not independent code quality. BZ was measured in the preceding sweep, not in the same worker invocation as fixed-s Direct-CS. No `n=640` results or earlier variable-s observations are included. |
| DeepBKZ | `deepbkz-plan.json`, `deepbkz-runs.jsonl.gz`: systematic `[1280,640]` GF(2), 12 seeds `20260815…20260826`, 60 matched pairs at `beta=19,20,21,22,25`, and 12 additional Direct-CS results at `beta=30`. The 12 `beta=30` ACM jobs were cancelled and excluded, not treated as timeouts, failures or paired comparisons. | 24 pinned workers on a dynamic queue, no per-beta barrier, under shared load. `elapsed_seconds` covers the full reduction. `adapter_seconds` includes `solver_seconds`; do not add them. Output is final first-basis-row weight, not the certified full-code minimum. At `beta=30`, final weights have mean 245.417, median 245.5, and minimum 242. |

The binary input and run members were matched byte-for-byte between the original n1280 ZIP and its source directory before exporting. In the public archive, result fields are allowlisted, binary rows are sorted by setting within each code, and original-file hashes are retained in the plan. In the nonbinary archive the systematic generators were regenerated with SageMath 10.10 and matched the matrix hash in every raw fixed-s and BZ result. Binary packed words use bit `i` for coordinate `i`; the input SHA-256 covers the concatenated fixed-width little-endian rows. Nonbinary words are digit strings in coordinate order; generator hashes cover row-major bytes with one field element per byte. GF(4) digits are Sage's polynomial-basis encoding, with multiplication modulo `x²+x+1`. DeepBKZ basis hashes cover the dimensions and generator rows as described by the worker. Recorded CPU indices are experimental metadata, not instructions for CPU choices on other hosts.

## Optional protocol replay

The commands below are optional; **do not run the full campaigns just to check the published results**. They print new records to stdout. Put new outputs and builds in a separate scratch directory, not in `data/`. Bit-for-bit historical executable hashes in the plans are provenance, not required for local builds; another toolchain or optimization level changes the binary and timing. Repeat a timed campaign only if you also control the process placement, CPU topology and concurrent load. Linux/WSL is needed for the native/ACM timing paths and this DeepBKZ adapter. The campaigns used Python 3.14-era RNG behavior; the local checks used SageMath 10.10 and GCC 16.2.0 for Sage/native paths.

### Binary direct sweep

```sh
python article_benchmarks/protocols/binary.py --check
```

This replays a single `k=15` code at `alpha=1`, `T=500` in both basis modes using only Python, comparing word and counters to the archived Python results. `--help` shows selectors; `--full-grid --workers 24` is an explicit opt-in to the original grid, for the methods requested. Input matrices are replayed directly from the archive. The same seeded coordinate stream is used by the C and Python Direct-CS paths. Direct-CS uses `s=optimal_s(n,k,2,1)` and `t=ceil(alpha*d_GV)`; `I` keeps the canonical ordered shortening basis and `U` changes it by a sampled invertible transform. Both use an initially empty incumbent and stop at the first word at/below `t`, otherwise returning the best visited word. The historical `gbd_old_c` instead uses `s=ceil(k/2)` and one left representative per collision key; even scanning the entire right list is not exact. The exact all-collisions C GBD is run with `S=∅`. ACM 994 is the local full-code CLI adapter, started once per code, single-threaded.

Build the optional native Direct-CS snapshot in this artifact and the in-repository exact collision C kernel:

```sh
build_dir=$(mktemp -d)
cc -std=c11 -O3 -Wall -Wextra -fPIC -shared \
  -o "$build_dir/direct.so" article_benchmarks/protocols/native_direct_cs.c
cc -std=c11 -O3 -Wall -Wextra -fPIC -shared \
  -o "$build_dir/exact.so" min_cw_gbd_q/src/binary_all_collisions/gbd_all_collisions.c
python article_benchmarks/protocols/binary.py --check \
  --method direct_python direct_c gbd_exact_c \
  --direct-library "$build_dir/direct.so" --exact-library "$build_dir/exact.so"
```

The isolated C/wrapper snapshot includes the later DeepBKZ `subcode_min` capability and retains the `I`/`U` first-hit behavior. It does not change the repository's core backend defaults; the original first-hit wrapper/binary hashes in the binary plan refer to earlier builds. For `--method acm994 --acm <file>`, build from the [official upstream release and repository adapter](../min_cw_gbd_q/src/acm994/NOTES.md); the GPL upstream source and executable are not bundled here. For `--method gbd_old_c --legacy-library <file>`, supply the historical binary GBD `build_and_search` ABI (artifact labeled `53f1a8e`), built from a legitimately obtained source copy. Its private/uncleared kernel is not redistributed; the public ctypes bridge documents its ABI. No substitute is used: the full five-method rerun needs this additional dependency, but checking its archived results does not.

### Nonbinary fixed-s and matched BZ

```sh
# Fast input-only regeneration and hash check; no codeword search:
sage -python article_benchmarks/protocols/nonbinary.py --export-codes

# A single q=3 code, alpha=1 repeat, both Direct-CS modes and BZ:
# historical_repo and ghws must point to the pinned checkouts below
sage -python article_benchmarks/protocols/nonbinary.py \
  --historical-repo "$historical_repo" --ghws "$ghws" --kind both --check
```

The [historical layout revision](https://github.com/ArtemChubinets/min_cw_gbd_q_refactored_clean/tree/f5c6c3ea62100e83449c6b2e3ece9c2cc1eaca71) provides `_projective_words` and the Sage/Python Zimmermann implementation. The BZ runner also uses [GHWs, revision `3af90be`](https://github.com/RodrigoSanJose/GHWs/tree/3af90be10ed712592f9a75cdb731e29741783266) to construct information sets; pass its clean checkout with `--ghws`. Neither dependency is vendored here. Keep both checkouts separate from the artifact branch. For each repeat, `first_hit` and `full_subcode` receive identical coordinate-draw streams. They use the same fixed `s`, selected at alpha 1; the working alpha changes only `t=ceil(alpha*d_GV)`. `first_hit` returns the first qualifying word and `full_subcode` returns the minimum of the first qualifying subcode, scanning one representative per nonzero scalar class with no random basis change. Either returns its best visited word if it uses all 1000 attempts without a hit. To cover the article's settings use `--all-settings` on each of the 12 `(q, seed)` inputs, preferably dispatching each selected code in its own process. The replay does not recreate the old multi-budget workload that ran alongside the archived BZ baseline; check immutable archives for manuscript timings. `--check` compares Direct-CS counters and words, but does not require reproducing BZ runtimes or timeout status on different hardware.

### DeepBKZ

```sh
python article_benchmarks/protocols/deepbkz.py --beta 30  # lists jobs, no Sage or solver

# Small [40,20] DeepBKZ integration smoke test, not an article measurement:
sage -python article_benchmarks/protocols/deepbkz.py --run --smoke \
  --codes-red "$codes_red" --direct-library "$build_dir/direct.so"
```

Use a clean checkout of [n7v/codes-red, revision `707332b`](https://github.com/n7v/codes-red/tree/707332bae0fbc42898c95f33a586cbaf04f47932) (MIT; not vendored). The worker verifies the revision and four upstream Sage source hashes. It injects only the `lwc.MW_Codeword_fast` boundary and runs `bkz_deep` with no preprocessing, no approximation control and natural termination (`rounds=-1`). ACM 994 operates on the whole current projected window after compressing away already-zero columns. Direct-CS computes `s=optimal_s(n₀,k₀,2,1)` on the **first** compressed window of each reduction, keeps that `s` across windows, and computes `t=ceil(0.65*d_GV)` per window. It uses `I`, `subcode_min`, and at most 2000 independently sampled coordinate sets per call. If `s>n_window-t` or no candidate is found, the adapter returns the first projected row. Returned windows are expanded to the original coordinates before reinsertion. A full-size replay requires explicit `--run --seed … --beta … --method …` plus the corresponding native library or ACM executable; `--cpu` is optional. This standalone worker does not recreate the historical 24-slot scheduler or cancelled jobs.
