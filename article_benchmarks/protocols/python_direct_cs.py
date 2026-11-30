"""Independent, standard-library-only implementation of binary paper Direct-C_S.

Bit i of a packed integer is coordinate i of the original code. An attempt
samples a coordinate set S, shortens on S (keeping full-length packed rows),
and Gray-enumerates the nonzero words of the resulting subcode. Mode U draws
an ordered uniform basis of that subcode; mode I keeps the ordered elimination
basis. Neither mode seeds the incumbent with an input generator row.
"""

from dataclasses import dataclass
from itertools import islice
from operator import index
from random import Random

__all__ = ["DirectCS", "Result", "search"]

_MASK64 = (1 << 64) - 1
_BASIS_SEED_XOR = 0x521A81A36D401991


@dataclass(frozen=True)
class Result:
    word: int | None
    weight: int | None
    s: int
    attempts: int
    words_scanned: int
    threshold_hit: bool


def _shorten(rows, coordinates):
    basis = list(rows)
    for c in coordinates:
        bit = 1 << c
        for p, row in enumerate(basis):
            if row & bit:
                break
        else:
            continue
        # All rows preceding the first pivot already vanish at this position.
        pivot = basis.pop(p)
        for j in range(p, len(basis)):
            if basis[j] & bit:
                basis[j] ^= pivot
    return basis


def _splitmix64(state):
    while True:
        state = (state + 0x9E3779B97F4A7C15) & _MASK64
        z = ((state ^ (state >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
        yield z ^ (z >> 31)


def _uniform_basis(basis, seed):
    ell = len(basis)
    mask = (1 << ell) - 1
    echelon = [0] * ell
    out = []
    # Reject coefficient vectors in the span of the previous draws. The
    # original coefficient vector (not its echelon residue) defines the row.
    for z in _splitmix64(seed):
        bits = residue = z & mask
        while residue:
            p = (residue & -residue).bit_length() - 1
            if not echelon[p]:
                echelon[p] = residue
                break
            residue ^= echelon[p]
        if not residue:
            continue
        row = 0
        while bits:
            bit = bits & -bits
            row ^= basis[bit.bit_length() - 1]
            bits ^= bit
        out.append(row)
        if len(out) == ell:
            return out


def search(rows, n, *, threshold, max_attempts, seed=None, s=None,
           choose_s=None, alpha=None, coordinate_sets=None, article=True,
           basis_mode="U", stop_mode="first_hit"):
    """Return a threshold hit according to stop_mode, or the strict best seen.

    ``first_hit`` returns the first qualifying word; ``subcode_min`` finishes
    the first qualifying shortened subcode and returns its minimum.

    ``rows`` must be an ordered, linearly independent basis, as for the native
    oracle (rank is not checked). This implementation supports paper mode
    only and observes the native bounds, including k <= 30. Pass fixed ``s``
    or a ``choose_s(n, k, 2, alpha)`` callback. The caller selects the integer
    threshold. Each trial is sampled independently (duplicates count), or
    consumed from the optional finite ``coordinate_sets`` replay iterable.
    A zero-dimensional shortened code produces no words but counts as a trial.
    If no candidate is seen, ``word`` and ``weight`` are both ``None``.

    An integer seed matches native coordinate and U-basis sampling on the
    same Python RNG implementation. The returned counters include only trials
    and words actually visited, through and including the first hit.
    """
    if not article:
        raise ValueError("the Python Direct-C_S oracle supports paper mode only")
    if stop_mode not in ("first_hit", "subcode_min"):
        raise ValueError("stop_mode must be 'first_hit' or 'subcode_min'")
    if basis_mode not in ("U", "I"):
        raise ValueError("basis_mode must be 'U' or 'I'")
    n, threshold, max_attempts = map(index, (n, threshold, max_attempts))
    rows = tuple(map(index, rows))
    k = len(rows)
    if not (1 <= k <= min(30, n) and n < 2**32 and 0 <= threshold <= n
            and 0 <= max_attempts < 2**32
            and all(0 < row and row.bit_length() <= n for row in rows)):
        raise ValueError("invalid generator, length, threshold or attempt limit")
    if s is None:
        if choose_s is None or alpha is None:
            raise ValueError("provide s or both choose_s and alpha")
        s = choose_s(n, k, 2, alpha)
    elif choose_s is not None:
        raise ValueError("s and choose_s are mutually exclusive")
    s = index(s)
    if not (1 <= threshold <= n and 1 <= s <= n - threshold and max_attempts >= 1):
        raise ValueError("paper mode requires 1 <= s <= n-threshold and a positive threshold and budget")

    rng = Random(seed)
    basis_rng = Random(None if seed is None else (index(seed) ^ _BASIS_SEED_XOR)) if basis_mode == "U" else None
    if coordinate_sets is None:
        population = range(n)
        coordinate_sets = (rng.sample(population, s) for _ in range(max_attempts))

    best = None
    best_weight = n + 1
    attempts = words_scanned = 0
    for item in islice(coordinate_sets, max_attempts):
        coordinates = sorted(map(index, item))
        if (len(coordinates) != s or len(set(coordinates)) != s
                or coordinates[0] < 0 or coordinates[-1] >= n):
            raise ValueError("invalid coordinate set")
        basis = _shorten(rows, coordinates)
        if basis_rng is not None:
            # Native generates one basis seed for every trial, even ell=0.
            trial_seed = basis_rng.getrandbits(64)
            if basis:
                basis = _uniform_basis(basis, trial_seed)
        attempts += 1
        word = 0
        end = 1 << len(basis)
        for step in range(1, end):
            word ^= basis[(step & -step).bit_length() - 1]
            w = word.bit_count()
            if 0 < w < best_weight:
                best, best_weight = word, w
                if stop_mode == "first_hit" and w <= threshold:
                    return Result(best, best_weight, s, attempts, words_scanned + step, True)
        words_scanned += end - 1
        if stop_mode == "subcode_min" and best_weight <= threshold:
            return Result(best, best_weight, s, attempts, words_scanned, True)
    return Result(best, best_weight if best is not None else None, s, attempts, words_scanned, False)


class DirectCS:
    """Drop-in search interface for paper mode; no library path is needed."""

    search = staticmethod(search)
