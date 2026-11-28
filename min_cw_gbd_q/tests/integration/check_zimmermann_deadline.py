"""Smoke check for the exact and time-capped minimum-word contracts."""
from time import monotonic

from sage.all import GF, matrix
from min_cw_gbd_q.zimmermann import ZimmermannTimeout, zimmermann_word

G = matrix(GF(4), [[1, 1, 0, 0], [0, 0, 1, 1]])
try:
    zimmermann_word(G, deadline=monotonic() - 1)
except ZimmermannTimeout as expired:
    assert expired.word in G.row_space() and expired.word.hamming_weight() == 2
else:
    raise AssertionError('expected timeout')
assert zimmermann_word(G, deadline=monotonic() + 30).hamming_weight() == 2
print('deadline and exact witness checks passed')
