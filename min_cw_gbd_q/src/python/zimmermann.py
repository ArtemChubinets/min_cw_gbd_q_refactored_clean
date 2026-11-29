"""Exact minimum-word search using the information sets from Sage GHWs.

Uses Rodrigo San-José's GHWs (https://doi.org/10.1145/3773284) as an
optional runtime dependency. The search here is specialized to r=1 and
retains a codeword witness rather than just a numerical upper bound.
"""

from itertools import combinations, product
from time import monotonic


class ZimmermannTimeout(TimeoutError):
    """Deadline expired; `word` is the best valid word so far, not certified."""

    def __init__(self, word):
        super().__init__('Brouwer–Zimmermann deadline expired')
        self.word = word


def zimmermann_word(KG, *, deadline=None):
    """Return a minimum nonzero word for an independent Sage generator basis.

    The input and output retain all original coordinates. A basis with zero
    rows has no nonzero word and returns None. This solver is single-threaded.
    `deadline`, if supplied, is an absolute time from time.monotonic().
    """
    k = KG.nrows()
    if not k:
        return None

    from GHWs import information
    from sage.all import vector

    field = KG.base_ring()
    best = min(KG.rows(), key=lambda word: word.hamming_weight())
    upper = best.hamming_weight()
    if upper == 1:
        return best

    if deadline is not None and monotonic() >= deadline:
        raise ZimmermannTimeout(best)
    _, matrices, overlaps = information(KG)
    nonzero = tuple(a for a in field if a != 0)
    for w in range(1, k + 1):
        # An unseen word has >= w+1 nonzeros on each searched information
        # set. Of these, at most overlap have already been counted in earlier
        # sets. A prefix giving the current upper bound is sufficient.
        lower = 0
        active = []
        for basis, overlap in zip(matrices, overlaps):
            active.append(basis)
            lower += max(0, w + 1 - overlap)
            if lower >= upper:
                break
        for support in combinations(range(k), w):
            if deadline is not None and monotonic() >= deadline:
                raise ZimmermannTimeout(best)
            rows = [basis.matrix_from_rows(support) for basis in active]
            # One representative per nonzero scalar orbit: the leading
            # coefficient is 1. Weight and zero coordinates are invariant.
            for i, rest in enumerate(product(nonzero, repeat=w - 1)):
                if deadline is not None and i % 256 == 0 and monotonic() >= deadline:
                    raise ZimmermannTimeout(best)
                coefficients = vector(field, (field.one(), *rest))
                for submatrix in rows:
                    candidate = coefficients * submatrix
                    weight = candidate.hamming_weight()
                    if weight < upper:
                        best, upper = candidate, weight
                        if upper == 1:
                            return best
        if lower >= upper:
            return best
    return best
