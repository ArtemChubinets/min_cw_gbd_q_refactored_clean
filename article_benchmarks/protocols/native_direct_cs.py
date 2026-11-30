"""Direct enumeration of shortened GF(2) subcodes with a threshold."""
import ctypes as ct
from dataclasses import dataclass
from itertools import islice
from math import comb
from operator import index
from pathlib import Path
from random import Random


@dataclass(frozen=True)
class Result:
    word: int | None
    weight: int | None
    s: int
    attempts: int
    words_scanned: int
    threshold_hit: bool


class DirectCS:
    def __init__(self, library):
        self.lib = ct.CDLL(str(Path(library).resolve(strict=True)))
        self.scan = self.lib.direct_cs_scan
        p64, p32 = ct.POINTER(ct.c_uint64), ct.POINTER(ct.c_uint32)
        u32 = ct.c_uint32
        self.scan.argtypes = [p64, u32, u32, p32, u32, u32, u32, p64, p32, p64]
        self.scan.restype = ct.c_int
        self.scan_article = self.lib.direct_cs_scan_article
        self.scan_article.argtypes = self.scan.argtypes + [p64]
        self.scan_article.restype = ct.c_int
        self.scan_article_i = getattr(self.lib, 'direct_cs_scan_article_i', None)
        if self.scan_article_i is not None:
            self.scan_article_i.argtypes = self.scan.argtypes
            self.scan_article_i.restype = ct.c_int
        self.scan_article_subcode_min = getattr(self.lib, 'direct_cs_scan_article_subcode_min', None)
        if self.scan_article_subcode_min is not None:
            self.scan_article_subcode_min.argtypes = self.scan_article.argtypes
            self.scan_article_subcode_min.restype = ct.c_int

    def search(self, rows, n, *, threshold, max_attempts, seed=None, s=None,
               choose_s=None, alpha=None, coordinate_sets=None, article=False,
               basis_mode='U', stop_mode='first_hit'):
        """Return a threshold hit according to stop_mode, or the best candidate seen.

        Ordered packed generator rows must be linearly independent. Provide s
        explicitly or choose_s(n,k,2,alpha). An explicit stream is useful for
        replay. In legacy mode, sample distinct sets with a seeded Python RNG;
        `s=0` scans the entire code at most once, threshold=0 disables early
        stopping, and the initial incumbent is the lightest row.

        With article=True, attempts may repeat and the incumbent starts empty.
        `basis_mode='U'` (default) randomizes each shortened basis;
        `basis_mode='I'` keeps the ordered shortened basis. The default
        `stop_mode='first_hit'` stops on the first word at most threshold.
        With `article=True, stop_mode='subcode_min'`, finish each attempt and
        stop on the minimum of the first subcode meeting the threshold.
        """
        if stop_mode not in ('first_hit', 'subcode_min'):
            raise ValueError("stop_mode must be 'first_hit' or 'subcode_min'")
        if stop_mode == 'subcode_min':
            if not article:
                raise ValueError("stop_mode='subcode_min' requires article=True")
            if self.scan_article_subcode_min is None:
                raise RuntimeError("native Direct-C_S library does not support subcode_min; rebuild it")
        if basis_mode not in ('U', 'I'):
            raise ValueError("basis_mode must be 'U' or 'I'")
        if basis_mode == 'I':
            if not article:
                raise ValueError("basis_mode='I' requires article=True")
            if self.scan_article_i is None:
                raise RuntimeError("native Direct-C_S library does not support basis_mode='I'; rebuild it")
        n, threshold, max_attempts = map(index, (n, threshold, max_attempts))
        rows = tuple(map(index, rows))
        k = len(rows)
        if not (1 <= k <= min(30, n) and n < 2**32 and 0 <= threshold <= n and
                0 <= max_attempts < 2**32 and all(0 < r and r.bit_length() <= n for r in rows)):
            raise ValueError('invalid generator, length, threshold or attempt limit')
        if s is None:
            if choose_s is None or alpha is None:
                raise ValueError('provide s or both choose_s and alpha')
            s = choose_s(n, k, 2, alpha)
        elif choose_s is not None:
            raise ValueError('s and choose_s are mutually exclusive')
        s = index(s)
        if not 0 <= s <= n:
            raise ValueError('s must be between 0 and n')
        if article and not (1 <= threshold <= n and 1 <= s <= n-threshold and max_attempts >= 1):
            raise ValueError('paper mode requires 1 <= s <= n-threshold and a positive threshold and budget')
        best = 0 if article else min(rows, key=int.bit_count)
        if not article and (best.bit_count() <= threshold or max_attempts == 0):
            return Result(best, best.bit_count(), s, 0, 0, best.bit_count() <= threshold)

        limbs = (n+63)//64
        mask = (1 << 64)-1
        flat = (ct.c_uint64*(k*limbs))(*(r >> (64*j)&mask for r in rows for j in range(limbs)))
        incumbent = (ct.c_uint64*limbs)(*(best >> (64*j)&mask for j in range(limbs)))
        rng, seen = Random(seed), set()
        limit = max_attempts if article else min(max_attempts, comb(n, s))
        ur = (Random(None if seed is None else (index(seed) ^ 0x521a81a36d401991))
              if basis_mode == 'U' else None)

        def samples():
            if article:
                source = (rng.sample(range(n), s) for _ in range(limit)) if coordinate_sets is None else coordinate_sets
                for item in islice(source, limit):
                    S = tuple(sorted(map(index, item)))
                    if len(S) != s or len(set(S)) != s or any(x < 0 or x >= n for x in S):
                        raise ValueError('invalid coordinate set')
                    yield S
                return
            if coordinate_sets is None:
                while len(seen) < limit:
                    S = tuple(sorted(rng.sample(range(n), s)))
                    if S not in seen:
                        seen.add(S)
                        yield S
            else:
                for item in coordinate_sets:
                    S = tuple(sorted(map(index, item)))
                    if len(S) != s or len(set(S)) != s or any(x < 0 or x >= n for x in S):
                        raise ValueError('invalid coordinate set')
                    if S not in seen:
                        seen.add(S)
                        yield S
                        if len(seen) == limit:
                            return

        stream = samples()
        attempts = words = 0
        hit = False
        batch_size = 1 if coordinate_sets is not None else 32
        while batch := list(islice(stream, batch_size)):
            coords = (ct.c_uint32*max(1, s*len(batch)))(*(x for S in batch for x in S))
            used, scanned = ct.c_uint32(), ct.c_uint64()
            args = (flat, n, k, coords, s, len(batch), threshold,
                    incumbent, ct.byref(used), ct.byref(scanned))
            if stop_mode == 'subcode_min':
                useeds = (None if ur is None else
                          (ct.c_uint64*len(batch))(*(ur.getrandbits(64) for _ in batch)))
                status = self.scan_article_subcode_min(*args, useeds)
            elif article and basis_mode == 'I':
                status = self.scan_article_i(*args)
            elif article:
                useeds = (ct.c_uint64*len(batch))(*(ur.getrandbits(64) for _ in batch))
                status = self.scan_article(*args, useeds)
            else:
                status = self.scan(*args)
            if status < 0:
                raise RuntimeError('native Direct-C_S scan failed')
            attempts += used.value
            words += scanned.value
            if status == 1:
                hit = True
                break
        best = sum(x << (64*j) for j, x in enumerate(incumbent))
        return Result(best or None, best.bit_count() if best else None, s, attempts, words, hit)
