# Direct-C_S over GF(2), with a native threshold scan

This is direct enumeration, not the C collision oracle. Given independent
packed generator rows, the C kernel imposes each coordinate constraint on the
ordered basis, then streams its kernel in reflected Gray order. It returns on
the first nonzero word whose Hamming weight is at most the target. If the
threshold is not met, it keeps the best word seen across all attempts,
including the lightest initial generator row. With `threshold=0`, the supplied
subcodes are completely scanned, but their union is not in general the whole
code. Set `s=0`, `threshold=0`, and `max_attempts=1` for full exact enumeration.

The coordinator (Python) can use an explicit `s` or the existing external
`qgbd_optimal_s.optimal_s` callback; it samples the same distinct sorted sets as
the earlier Python runner with the same seed. The C library performs kernel
construction, enumeration, XOR, popcount and threshold/record updates. At most
32 sampled coordinate sets are passed per batch; only sets actually visited in
C count as attempts, and the scan stops inside a batch at a qualifying word.
Inputs and output retain their coordinates; bit i of a packed integer is
coordinate i. The supported block dimension is 1 through 30.

```bash
cc -std=c11 -O3 -march=native -Wall -Wextra -fPIC -shared \
  -o /tmp/libqgbd_direct_cs.so min_cw_gbd_q/src/c/binary_direct_cs/direct_cs.c
PYTHONPATH="$PWD" python min_cw_gbd_q/tests/integration/test_binary_direct_cs.py /tmp/libqgbd_direct_cs.so
```

```python
from min_cw_gbd_q.src.binary_direct_cs.oracle import DirectCS
from qgbd_optimal_s import optimal_s  # a separately supplied model

# B is the generator of the projected and punctured GF(2) BKZ window.
k, n = B.nrows(), B.ncols()
rows = [sum(1 << j for j, bit in enumerate(row) if bit) for row in B.rows()]
solver = DirectCS('/tmp/libqgbd_direct_cs.so')
result = solver.search(rows, n, choose_s=optimal_s, alpha=0.7,
                       threshold=t_stop, max_attempts=5000, seed=seed)
```

## Updated Direct-C_S paper mode

Set `article=True` to use the Direct-C_S pseudocode from the paper's
`direct-cs-rewrite` branch (commit `45906bd`). The incumbent starts empty,
sets are drawn independently so repetitions are allowed, and each attempt
changes the basis by a fresh pseudorandom invertible matrix before scanning.
The C implementation samples an ordered basis by rejecting coefficient rows
in the span of the preceding rows. Over GF(2) the nonzero words are already
one representative per projective class. If no nonzero word was visited,
`word` and `weight` are `None`. The default remains the historical replay
mode described above, with ordered kernel bases and deduplicated sets.

With `article=True`, `basis_mode='I'` keeps the ordered kernel basis; the
 default `basis_mode='U'` applies the random basis change. The default
`stop_mode='first_hit'` returns the first word of weight at most `threshold`.
The opt-in `stop_mode='subcode_min'` scans every nonzero word for the
current `S`, then returns the minimum word of the first qualifying subcode.
If no subcode qualifies, it returns the best word found across the attempts.
This is exact only within each sampled subcode, not over the full input code.
The basis mode can affect which tied word is returned but not its weight
in `subcode_min` mode. Rebuild the C library to use the new option.

For the BKZ experiment, call the external `optimal_s` only on the first
projected/punctured block with alpha=1.0 and pass its resulting `s` explicitly
for all windows. Actual search thresholds use alpha=0.7 and the respective
window's GV reference. Both modes use the actual dimension `k - rank(G[:, S])`;
`k-s` is only the full-column-rank case. The Poisson model guides parameter
choice but is not a guarantee of success or optimal wall-clock time.
