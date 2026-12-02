# Minimum Weight Codeword Search over F_q

Generalized Birthday Decoding for linear codes over finite fields.

## Repository layout

```text
min_cw_gbd_q/
|-- __init__.py                 Public API
|-- core.py                     q-ary GBD implementation
|-- oracles.py                  Oracle selection and adapters
|-- direct_enumeration.py       Exact enumeration through a kernel basis
|-- utils_q.py                  Finite-field conversion helpers
|-- estimates_q.py              Complexity and probability estimates
|-- article_theory.py           Formulae used in the paper
|-- src/
|   |-- c/                      C backend and Makefile
|   |-- cython/                 Cython backend
|   `-- python/                 Python wrappers
|-- tests/
|   |-- sage/                   Finite-field and brute-force oracle tests
|   |-- python/                 Theory and runtime contract tests
|   `-- integration/            Optional external-backend tests
`-- benchmarks/
    |-- theory_validation/      Reproducible experiments used in the paper
    `-- bounded_runner/         Bounded benchmark runner

```

The article is in the separate [paper repository](https://github.com/ArtemChubinets/min_cw_GBD_Fq).

## Requirements

- SageMath
- Python 3 available in the SageMath environment
- A C compiler and `make` for rebuilding the optional C backend

Run commands from the repository root so that `min_cw_gbd_q` is importable.

## Run Brouwer–Zimmermann in one command

From the repository root, with the Python from a SageMath environment active:

```bash
python run_bz.py --q 5 --n 320 --k 8 --seed 12345
```

Change `--q`, `--n`, and `--k` to generate a random systematic code over your field. For an existing generator matrix, use `python run_bz.py --q 5 --matrix matrix.json` instead. The file is a JSON array of rows (for example, `[[1,0,2],[0,1,3]]`); entries use Sage's `GF(q).from_integer` encoding, and rows must be linearly independent.

Nonbinary fields always use Sage. For `q=2`, Sage remains the default, or you can explicitly select either backend on the same input:

```bash
python run_bz.py --q 2 --n 1280 --k 20 --seed 12345 --backend sage
python run_bz.py --q 2 --n 1280 --k 20 --seed 12345 --backend c
```

The Sage backend fetches the pinned GHWs revision into a temporary directory (Git and internet access required); use `--ghws /path/to/GHWs-checkout` to run offline. The C backend uses [ACM 994](min_cw_gbd_q/src/acm994/NOTES.md), not GHWs. If no binary is installed, the command builds it automatically on the first C run (Linux/WSL, internet, `curl`, GNU `patch` and an OpenMP-capable C compiler). Alternatively pass `--acm-executable /path/to/acm994-codeword`. Both commands use Sage to prepare the input; `--backend c` runs the search itself in C.

Output is JSON with the backend, minimum weight, word and elapsed solver time; dependency setup and input generation are excluded. With optional `--timeout 900`, Sage can return `timeout_incumbent` (best word found, not certified); C returns `timeout` with null weight and word. There are no `alpha` or `T` settings for these exact solvers.

## Choosing `s` for Direct-C_S

The standalone [qgbd_optimal_s.py](qgbd_optimal_s.py) module is the calculator used in the article's Direct-C_S benchmark protocols. It needs only Python's standard library:

```bash
python -c "from qgbd_optimal_s import optimal_s; print(optimal_s(640, 22, 2, 1.0))"
python -m unittest discover -s min_cw_gbd_q/tests/python -p test_qgbd_optimal_s.py
```

`optimal_s(n, k, q, alpha)` returns the number of coordinates to fix to zero. It evaluates every feasible `s` from `1` to `min(k-1, n-t-1)`, where `t = ceil(alpha * d_GV)`, and minimizes the estimated field-operation cost `(prep + enum) / p_success`. The example returns `13`; this is a minimum of the model, not a guarantee of the fastest measured runtime. An empty feasible range raises `ValueError`.

For the binary native search, pass `choose_s=optimal_s` and `alpha=...`, or compute `s` once and pass it explicitly. See the [Direct-C_S backend instructions](min_cw_gbd_q/src/binary_direct_cs/README.md). This is a different model from `estimates_q.find_optimal_s`, which estimates the cost of the older collision-based GBD algorithm. The Brouwer–Zimmermann runner above does not use `s`.

## Core test suite

```bash
sage min_cw_gbd_q/tests/sage/test_utils_q.sage
sage min_cw_gbd_q/tests/sage/test_estimates_q.sage
sage min_cw_gbd_q/tests/sage/test_oracle.sage
python3 min_cw_gbd_q/tests/python/test_article_theory.py
python3 min_cw_gbd_q/tests/python/test_theory_contract.py
python3 min_cw_gbd_q/tests/python/test_theory_runner.py
python3 min_cw_gbd_q/tests/python/test_gf3_fix_smoke.py
```

The optional binary-dispatch integration test requires the sibling binary GBD backend. Point `MIN_CW_GBD_BINARY_PARENT` to the directory containing the `min_cw_gbd` package:

```bash
MIN_CW_GBD_BINARY_PARENT=/path/to/binary/backend \
  sage min_cw_gbd_q/tests/integration/test_binary_dispatch.sage
```

Without that dependency the integration test reports `SKIP`.

## C backend

```bash
make -C min_cw_gbd_q/src/c
```

## Theory-validation experiment

```bash
python3 min_cw_gbd_q/benchmarks/theory_validation/theory_runner.py --help
```

See `min_cw_gbd_q/benchmarks/theory_validation/README.md` for the experiment layout and artifacts.

## Selecting an oracle

```python
from min_cw_gbd_q import find_min_weight_codeword

word = find_min_weight_codeword(C, algorithm='enumeration', S=[0, 3])
```

`C` is a SageMath linear code. For the exact algorithms `S` is a set of zero-based coordinates that must vanish, and omitting it searches the whole code. These algorithms return a nonzero minimum-weight word in the original coordinates or `None` if the restricted subcode is zero. Searching a large code without a filter can take exponential time.

| `algorithm` | Backend |
|---|---|
| `gbd` (default) | Original probabilistic GBD API, including binary dispatch. Leave `S` unset; existing GBD options still apply. |
| `gbd_collision` | Exact q-ary collision search for one fixed `S`. |
| `enumeration` | Exact enumeration using the left kernel of the restricted generator matrix. |
| `binary_c` | Exact, full-collision binary C backend. Pass `library=...` or set `QGBD_BINARY_C_LIBRARY`. |
| `acm994` | Binary Brouwer–Zimmermann adapter returning the word. Pass `executable=...` or set `QGBD_ACM994_EXECUTABLE`. |
| `sage_gap` | Sage/GAP exact oracle. |

Existing `min_cw_gbd_q(C, ...)` calls remain supported. The historical binary C implementation and the new exhaustive-collision C implementation are different backends and are not substituted for one another.

Build the native oracles using the [binary C instructions](min_cw_gbd_q/src/binary_all_collisions/) or [ACM 994 instructions](min_cw_gbd_q/src/acm994/NOTES.md). A direct comparison without BKZ can be launched from the Sage Python environment:

```bash
python min_cw_gbd_q/benchmarks/direct_oracle_comparison.py \
  --case 2,640,22,11 --trials 12 --seed 400 \
  --binary-c-library /path/to/libqgbd_all_collisions.so \
  --acm994 /path/to/acm994-codeword --budget-seconds 1710 --json-out direct_results.json
```

`--case` takes `q,n,k,|S|`. Saved timings, exact-weight counts and per-input records are in [tests/results/direct_oracles](min_cw_gbd_q/tests/results/direct_oracles/). See its README for timing boundaries and reproduction notes.

## Authors

- Vsevolod Tsedilin
- Artem Chubinets
