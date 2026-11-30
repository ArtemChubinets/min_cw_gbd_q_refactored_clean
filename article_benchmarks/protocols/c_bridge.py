# -*- coding: utf-8 -*-
"""Bridge to C library min_cw_gbd_c.so.
Loading .so, ctypes types, wrappers.
"""
import ctypes
import os


def load_c_library(so_path=None):
    if so_path is None:
        so_path = os.path.join(os.path.dirname(__file__), "min_cw_gbd_c.so")
    if not os.path.exists(so_path):
        return None, False
    try:
        lib = ctypes.CDLL(so_path)
        lib.build_and_search.argtypes = [
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_int,              # no_tail
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int),  # l2_scanned_out
        ]
        lib.build_and_search.restype = ctypes.c_int
        return lib, True
    except Exception:
        return None, False


MASK64 = (1 << 64) - 1


def flatten(arr, nw):
    """Flatten list of ints into c_uint64 array, each int -> nw words."""
    flat_len = len(arr) * nw
    FlatType = ctypes.c_uint64 * flat_len
    flat = FlatType()
    for i, v in enumerate(arr):
        for j in range(nw):
            shifted = v >> (j * 64)
            flat[i * nw + j] = shifted & MASK64
    return flat


def gbd_search_c(lib, rows1_int, keys1, rows2_int, keys2, n, s, target_w,
                 collision_depth=0.0, no_tail=0):
    """Call C build_and_search with correct multi-word signature.
    Returns (found, result_int, weight, l2_scanned)."""
    k1 = len(rows1_int)
    k2 = len(rows2_int)
    num_words = (n + 63) // 64

    arr_rows1 = flatten(rows1_int, num_words)
    arr_keys1 = flatten(keys1, num_words)
    arr_rows2 = flatten(rows2_int, num_words)
    arr_keys2 = flatten(keys2, num_words)

    out_vec = (ctypes.c_uint64 * num_words)()
    out_weight = ctypes.c_int(0)
    out_l2_scanned = ctypes.c_int(0)

    found = lib.build_and_search(
        arr_rows1, arr_keys1, k1,
        arr_rows2, arr_keys2, k2,
        s, target_w, num_words,
        ctypes.c_double(collision_depth),
        ctypes.c_int(no_tail),
        out_vec, ctypes.byref(out_weight),
        ctypes.byref(out_l2_scanned),
    )

    result = 0
    for j in range(num_words):
        result |= out_vec[j] << (j * 64)

    return bool(found), result, out_weight.value, out_l2_scanned.value
