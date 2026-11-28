"""Three paired length-512 codes per field, with bounded full-code search."""
import argparse
import json
import os
from random import Random
from time import monotonic, perf_counter

from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed
from min_cw_gbd_q.direct_enumeration import minimum_weight_by_enumeration
from min_cw_gbd_q.oracles import shortening_basis
from min_cw_gbd_q.zimmermann import ZimmermannTimeout, zimmermann_word

PARAMETERS = {3: 14, 4: 12, 5: 10, 7: 8}
SEEDS = (613, 827, 1051)
N = 512
BZ_SECONDS = 34 * 60


def emit(event, **record):
    print(json.dumps(dict(event=event, **record), ensure_ascii=True), flush=True)


def main(q):
    field = GF(q)
    if q not in PARAMETERS:
        raise ValueError(q)
    k, n = PARAMETERS[q], N
    s = k // 2
    cpu = sorted(os.sched_getaffinity(0))
    emit('worker', q=q, n=n, k=k, s=s, cpu=cpu, bz_budget_s=BZ_SECONDS)
    for i, seed in enumerate(SEEDS):
        set_random_seed(seed)
        G = identity_matrix(field, k).augment(random_matrix(field, k, n - k))
        if field.is_prime_field():
            G = matrix(field, k, n, G.list(), implementation='generic')
        details = dict(q=q, n=n, k=k, rate=k/n, seed=seed, s=s, cpu=cpu)
        emit('start', **details)
        for method in (('gray', 'bz') if i != 1 else ('bz', 'gray')):
            info = {}
            status = 'exact_subcode' if method == 'gray' else 'exact_full'
            start = perf_counter()
            if method == 'gray':
                S = sorted(Random(seed * 1000 + n * 2 + k).sample(range(n), s))
                KG = shortening_basis(G, S)
                if field.is_prime_field():
                    KG = matrix(field, KG.nrows(), n, KG.list(), implementation='generic')
                word = minimum_weight_by_enumeration(KG)
                info.update(S=S, dim=int(KG.nrows()))
            else:
                try:
                    word = zimmermann_word(G, deadline=monotonic() + BZ_SECONDS)
                except ZimmermannTimeout as timeout:
                    word = timeout.word
                    status = 'timeout_incumbent'
            duration = perf_counter() - start
            if (word is None or len(word) != n or word.base_ring() != field
                    or not word.hamming_weight() or word not in G.row_space()
                    or any(word[j] for j in info.get('S', []))):
                raise AssertionError((details, method, 'invalid word'))
            emit('result', **details, method=method, status=status,
                 seconds=duration, weight=int(word.hamming_weight()), **info)
        emit('done', **details)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int, choices=PARAMETERS)
    main(parser.parse_args().q)
