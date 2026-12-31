"""Unit and parity tests for optional Nytro acceleration in LaminDB."""

from __future__ import annotations

import numpy as np

from lamindb.core import _nytro_accel


def test_csr_scatter_helpers_parity():
    data = np.array([1.5, -2.25, 3.0], dtype=np.float32)
    indices = np.array([2, 5, 8], dtype=np.int32)
    n_src = 12

    dense = _nytro_accel.csr_to_dense_f32(data, indices, n_src)
    if dense is not None:
        expected = np.zeros(n_src, dtype=np.float32)
        expected[indices] = data
        assert np.allclose(dense, expected, atol=0.0)

    var_idxs_join = np.array([5, 8, 1], dtype=np.int64)
    inv_map = _nytro_accel.build_inner_inv_map(var_idxs_join, n_src)
    inner = _nytro_accel.csr_scatter_inner_f32(data, indices, inv_map, len(var_idxs_join))
    if inner is not None:
        expected_inner = np.array([-2.25, 3.0, 0.0], dtype=np.float32)
        assert np.allclose(inner, expected_inner, atol=0.0)

    var_map_outer = np.arange(n_src, dtype=np.int32)[::-1].copy()
    outer = _nytro_accel.csr_scatter_outer_f32(data, indices, var_map_outer, n_src)
    if outer is not None:
        expected_outer = np.zeros(n_src, dtype=np.float32)
        expected_outer[var_map_outer[indices]] = data
        assert np.allclose(outer, expected_outer, atol=0.0)


def test_inv_freq_weights_parity():
    codes = np.array([0, 1, 0, 2, 0, 1], dtype=np.int32)
    counts = np.bincount(codes)
    w = _nytro_accel.inv_freq_weights_from_codes(codes, counts, None)
    if w is not None:
        expected = 1.0 / counts[codes].astype(np.float64)
        assert np.allclose(w, expected, atol=1e-12)

    w_scaled = _nytro_accel.inv_freq_weights_from_codes(codes, counts, 2.0)
    if w_scaled is not None:
        c_f = counts[codes].astype(np.float64)
        assert np.allclose(w_scaled, 2.0 / (c_f + 2.0), atol=1e-12)


def test_jaro_winkler_cdist_parity():
    qs = ["TP53", "BRCA1"]
    rs = ["TP53", "BRCA2"]
    mat = _nytro_accel.jaro_winkler_cdist(qs, rs)
    if mat is not None:
        assert mat.shape == (2, 2)
        assert mat[0, 0] == 1.0
        assert mat[1, 1] > 0.8
