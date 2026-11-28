"""Small single-worker check; launch one instance per field via taskset."""

import argparse
import os
from statistics import median
from time import perf_counter_ns

from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed

from min_cw_gbd_q.direct_enumeration import minimum_weight_by_enumeration
from min_cw_gbd_q.oracles import shortening_basis
from min_cw_gbd_q.zimmermann import zimmermann_word


def main(q):
    field = GF(q)
    a = field.gen()
    fixtures = [
        matrix(field, 0, 5),
        matrix(field, [[0, 1, a, 1, 0]]),
        matrix(field, [[1, 1, 0], [0, 1, 0]]),
        matrix(field, [[1, 1, 0, 0], [0, 0, 1, 1]]),
    ]
    records = {f'dim{k}': [[], []] for k in (2, 3, 4)}
    checked = 0

    def check(KG, S=(), seed=0, sample=None):
        nonlocal checked
        methods = (minimum_weight_by_enumeration, zimmermann_word)
        words = [None, None]
        for i in (range(2) if seed % 2 == 0 else reversed(range(2))):
            start = perf_counter_ns()
            words[i] = methods[i](KG)
            stop = perf_counter_ns()
            if sample is not None:
                sample[i].append((stop - start) / 1e6)
        if not KG.nrows():
            assert words == [None, None], (q, KG, words)
        else:
            for word in words:
                assert word is not None and word.base_ring() == field and word.hamming_weight() > 0
                assert len(word) == KG.ncols() and word in KG.row_space() and not any(word[i] for i in S)
            assert words[0].hamming_weight() == words[1].hamming_weight(), (q, seed, KG, words)
        checked += 1

    for KG in fixtures:
        check(KG)
    for k in (2, 3, 4):
        for seed in range(10):
            set_random_seed(400 + seed)
            G = identity_matrix(field, k + 2).augment(random_matrix(field, k + 2, 12))
            # Two independent coordinate constraints leave exactly k rows.
            S = (0, k + 1)
            KG = shortening_basis(G, S)
            assert KG.nrows() == k
            check(KG, S, seed, records[f'dim{k}'])
    print(f'GF({q}) affinity={sorted(os.sched_getaffinity(0))} passed={checked}')
    for name, (gray, bz) in records.items():
        print(f'GF({q}) {name} Gray={median(gray):.4f} ms Zimmermann={median(bz):.4f} ms (n={len(gray)})')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('q', type=int, choices=(3, 4, 5, 7))
    main(parser.parse_args().q)
