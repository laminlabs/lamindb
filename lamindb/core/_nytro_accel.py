"""Optional Nytro-accelerated primitives for LaminDB hot paths.

All helpers honor ``LAMINDB_DISABLE_NYTRO=1`` and fall back cleanly when
``nytro`` is not installed.
"""

from __future__ import annotations

import os
from typing import Any

_DISABLED = os.environ.get("LAMINDB_DISABLE_NYTRO", "").strip().lower() in {
    "1",
    "true",
    "yes",
}
_NYTRO_CHECKED = False
_NYTRO_MOD: Any = None
_KERNELS: dict[str, Any] = {}


def _load_nytro() -> Any | None:
    global _NYTRO_CHECKED, _NYTRO_MOD
    if _DISABLED:
        return None
    if _NYTRO_CHECKED:
        return _NYTRO_MOD
    _NYTRO_CHECKED = True
    try:
        import nytro
        from nytro.stdlib import codecs

        _NYTRO_MOD = (nytro, codecs)
    except Exception:
        _NYTRO_MOD = None
    return _NYTRO_MOD


def is_available() -> bool:
    """Return True when Nytro acceleration is active."""
    return _load_nytro() is not None


def _get_csr_scatter_outer_f32() -> Any | None:
    if "csr_outer_f32" in _KERNELS:
        return _KERNELS["csr_outer_f32"]
    loaded = _load_nytro()
    if loaded is None:
        return None
    from nytro import MutSlice, Slice, f32, i32, requires, verified

    @verified
    def _csr_scatter_outer_f32(
        data: Slice[f32],
        indices: Slice[i32],
        var_map: Slice[i32],
        out: MutSlice[f32],
        n_nnz: i32,
        n_out: i32,
    ):
        requires(n_nnz >= 0)
        requires(n_out >= 0)
        requires(len(data) >= n_nnz)
        requires(len(indices) >= n_nnz)
        requires(len(out) >= n_out)
        for i in range(n_out):
            out[i] = 0.0
        for j in range(n_nnz):
            idx = indices[j]
            if idx >= 0 and idx < len(var_map):
                dst = var_map[idx]
                if dst >= 0 and dst < n_out:
                    out[dst] = data[j]

    _KERNELS["csr_outer_f32"] = _csr_scatter_outer_f32
    return _csr_scatter_outer_f32


def _get_csr_scatter_inner_f32() -> Any | None:
    if "csr_inner_f32" in _KERNELS:
        return _KERNELS["csr_inner_f32"]
    loaded = _load_nytro()
    if loaded is None:
        return None
    from nytro import MutSlice, Slice, f32, i32, requires, verified

    @verified
    def _csr_scatter_inner_f32(
        data: Slice[f32],
        indices: Slice[i32],
        inv_var_map: Slice[i32],
        out: MutSlice[f32],
        n_nnz: i32,
        n_out: i32,
    ):
        requires(n_nnz >= 0)
        requires(n_out >= 0)
        requires(len(data) >= n_nnz)
        requires(len(indices) >= n_nnz)
        requires(len(out) >= n_out)
        for i in range(n_out):
            out[i] = 0.0
        for j in range(n_nnz):
            idx = indices[j]
            if idx >= 0 and idx < len(inv_var_map):
                dst = inv_var_map[idx]
                if dst >= 0 and dst < n_out:
                    out[dst] = data[j]

    _KERNELS["csr_inner_f32"] = _csr_scatter_inner_f32
    return _csr_scatter_inner_f32


def _get_csr_to_dense_f32() -> Any | None:
    if "csr_dense_f32" in _KERNELS:
        return _KERNELS["csr_dense_f32"]
    loaded = _load_nytro()
    if loaded is None:
        return None
    from nytro import MutSlice, Slice, f32, i32, requires, verified

    @verified
    def _csr_to_dense_f32(
        data: Slice[f32],
        indices: Slice[i32],
        out: MutSlice[f32],
        n_nnz: i32,
        n_out: i32,
    ):
        requires(n_nnz >= 0)
        requires(n_out >= 0)
        requires(len(data) >= n_nnz)
        requires(len(indices) >= n_nnz)
        requires(len(out) >= n_out)
        for i in range(n_out):
            out[i] = 0.0
        for j in range(n_nnz):
            idx = indices[j]
            if idx >= 0 and idx < n_out:
                out[idx] = data[j]

    _KERNELS["csr_dense_f32"] = _csr_to_dense_f32
    return _csr_to_dense_f32


def _get_inv_freq_weights_f64() -> Any | None:
    if "inv_freq_f64" in _KERNELS:
        return _KERNELS["inv_freq_f64"]
    loaded = _load_nytro()
    if loaded is None:
        return None
    from nytro import MutSlice, Slice, f64, i32, i64, requires, verified

    @verified
    def _inv_freq_weights_f64(
        codes: Slice[i32],
        counts: Slice[i64],
        out: MutSlice[f64],
        n: i32,
        use_scaler: i32,
        scaler: f64,
    ):
        requires(n >= 0)
        requires(len(codes) >= n)
        requires(len(out) >= n)
        requires(len(counts) >= 1)
        requires(scaler >= 0.0)
        for i in range(n):
            c = codes[i]
            cnt = 1
            if c >= 0 and c < len(counts):
                cnt = counts[c]
            if cnt <= 0:
                cnt = 1
            cnt_f = float(cnt)
            if use_scaler != 0:
                denom = cnt_f + scaler
                if denom > 0.0:
                    out[i] = scaler / denom
                else:
                    out[i] = 0.0
            else:
                out[i] = 1.0 / cnt_f

    _KERNELS["inv_freq_f64"] = _inv_freq_weights_f64
    return _inv_freq_weights_f64


def csr_scatter_outer_f32(
    data: Any, indices: Any, var_map: Any, n_out: int
) -> Any | None:
    """Scatter a sparse CSR row through var_map into a dense float32 buffer."""
    fn = _get_csr_scatter_outer_f32()
    if fn is None:
        return None
    import numpy as np

    d32 = np.ascontiguousarray(data, dtype=np.float32)
    idx32 = np.ascontiguousarray(indices, dtype=np.int32)
    vmap32 = np.ascontiguousarray(var_map, dtype=np.int32)
    out = np.empty(n_out, dtype=np.float32)
    fn(d32, idx32, vmap32, out, int(d32.shape[0]), int(n_out))
    return out


def build_inner_inv_map(var_idxs_join: Any, n_src_vars: int) -> Any:
    """Build inverse mapping array (n_src_vars -> dst_idx or -1) for inner CSR scatter."""
    import numpy as np

    inv_map = np.full(n_src_vars, -1, dtype=np.int32)
    v_arr = np.asarray(var_idxs_join, dtype=np.int32)
    inv_map[v_arr] = np.arange(len(v_arr), dtype=np.int32)
    return inv_map


def csr_scatter_inner_f32(
    data: Any, indices: Any, inv_var_map: Any, n_out: int
) -> Any | None:
    """Fused CSR inner-join scatter directly into n_out float32 buffer (skips full n_src_vars alloc)."""
    fn = _get_csr_scatter_inner_f32()
    if fn is None:
        return None
    import numpy as np

    d32 = np.ascontiguousarray(data, dtype=np.float32)
    idx32 = np.ascontiguousarray(indices, dtype=np.int32)
    inv32 = np.ascontiguousarray(inv_var_map, dtype=np.int32)
    out = np.empty(n_out, dtype=np.float32)
    fn(d32, idx32, inv32, out, int(d32.shape[0]), int(n_out))
    return out


def csr_to_dense_f32(data: Any, indices: Any, n_out: int) -> Any | None:
    """Scatter a sparse CSR row into a dense float32 buffer."""
    fn = _get_csr_to_dense_f32()
    if fn is None:
        return None
    import numpy as np

    d32 = np.ascontiguousarray(data, dtype=np.float32)
    idx32 = np.ascontiguousarray(indices, dtype=np.int32)
    out = np.empty(n_out, dtype=np.float32)
    fn(d32, idx32, out, int(d32.shape[0]), int(n_out))
    return out


def inv_freq_weights_from_codes(
    codes: Any, counts: Any, scaler: float | None = None
) -> Any | None:
    """Compute inverse-frequency weights from integer category codes via Nytro."""
    fn = _get_inv_freq_weights_f64()
    if fn is None:
        return None
    import numpy as np

    c32 = np.ascontiguousarray(codes, dtype=np.int32)
    cnt64 = np.ascontiguousarray(counts, dtype=np.int64)
    n = int(c32.shape[0])
    out = np.empty(n, dtype=np.float64)
    use_scaler = 1 if scaler is not None else 0
    s_val = float(scaler) if scaler is not None else 0.0
    fn(c32, cnt64, out, n, use_scaler, s_val)
    return out


def validate_utf8_bytes(data: bytes) -> bool | None:
    """Fast SIMD UTF-8 validation for large run artifacts."""
    if len(data) < 65536:
        return None
    loaded = _load_nytro()
    if loaded is None:
        return None
    _, codecs = loaded
    status, _ = codecs.validate_utf8(data)
    return bool(status >= 0)


def _get_jaro_winkler_cdist_u8() -> Any | None:
    if "jw_cdist_u8" in _KERNELS:
        return _KERNELS["jw_cdist_u8"]
    if _load_nytro() is None:
        return None
    from nytro import (
        MutSlice2D,
        Slice,
        cols,
        decreases,
        f64,
        i32,
        i64,
        invariant,
        prange,
        requires,
        rows,
        u8,
        u64,
        verified,
    )

    @verified
    def _jaro_winkler_cdist_u8(
        buf_q: Slice[u8],
        starts_q: Slice[i64],
        lens_q: Slice[i64],
        buf_r: Slice[u8],
        starts_r: Slice[i64],
        lens_r: Slice[i64],
        out: MutSlice2D[f64],
        nq: i32,
        nr: i32,
    ):
        requires(nq >= 0)
        requires(nr >= 0)
        requires(nq <= 100000)
        requires(nr <= 100000)
        requires(len(buf_q) >= 1)
        requires(len(buf_r) >= 1)
        requires(len(starts_q) >= nq)
        requires(len(lens_q) >= nq)
        requires(len(starts_r) >= nr)
        requires(len(lens_r) >= nr)
        requires(rows(out) >= nq)
        requires(cols(out) >= nr)
        for qi in prange(0, nq):
            sq: i64 = starts_q[qi]
            lq: i64 = lens_q[qi]
            for rj in range(nr):
                sr: i64 = starts_r[rj]
                lr: i64 = lens_r[rj]
                if lq == 0 and lr == 0:
                    out[qi, rj] = 1.0
                elif lq == 0 or lr == 0:
                    out[qi, rj] = 0.0
                elif sq >= 0 and sq <= 1000000000 and lq > 0 and lq <= 64 and sr >= 0 and sr <= 1000000000 and lr > 0 and lr <= 64:
                    if sq + lq <= len(buf_q) and sr + lr <= len(buf_r):
                        max_len: i64 = lq
                        if lr > max_len:
                            max_len = lr
                        match_dist: i64 = (max_len // 2) - 1
                        if match_dist < 0:
                            match_dist = 0
                        ma: u64 = u64(0)
                        mb: u64 = u64(0)
                        matches: i64 = 0
                        for i in range(lq):
                            lo: i64 = i - match_dist
                            if lo < 0:
                                lo = 0
                            hi: i64 = i + match_dist + 1
                            if hi > lr:
                                hi = lr
                            ch: u8 = buf_q[sq + i]
                            for k in range(lo, hi):
                                bit_k: u64 = u64(1) << u64(k & 63)
                                if (mb & bit_k) == u64(0) and ch == buf_r[sr + k]:
                                    ma = ma | (u64(1) << u64(i & 63))
                                    mb = mb | bit_k
                                    if matches < 64:
                                        matches += 1
                                    break
                        if matches == 0:
                            out[qi, rj] = 0.0
                        else:
                            t: i64 = 0
                            k_pos: i64 = 0
                            for i in range(lq):
                                if (ma & (u64(1) << u64(i & 63))) != u64(0):
                                    while k_pos < lr and (mb & (u64(1) << u64(k_pos & 63))) == u64(0):
                                        invariant(k_pos >= 0)
                                        invariant(k_pos <= lr)
                                        decreases(lr - k_pos)
                                        k_pos += 1
                                    if k_pos < lr:
                                        if buf_q[sq + i] != buf_r[sr + k_pos]:
                                            if t < 64:
                                                t += 1
                                        k_pos += 1
                            m_f: f64 = float(matches)
                            if m_f > 0.0:
                                jaro: f64 = (m_f / float(lq) + m_f / float(lr) + (m_f - float(t // 2)) / m_f) / 3.0
                                if jaro > 0.7:
                                    pref: i64 = 0
                                    max_p: i64 = 4
                                    if lq < max_p:
                                        max_p = lq
                                    if lr < max_p:
                                        max_p = lr
                                    for p in range(max_p):
                                        if buf_q[sq + p] == buf_r[sr + p]:
                                            pref += 1
                                        else:
                                            break
                                    out[qi, rj] = jaro + float(pref) * 0.1 * (1.0 - jaro)
                                else:
                                    out[qi, rj] = jaro
                            else:
                                out[qi, rj] = 0.0
                    else:
                        out[qi, rj] = -1.0
                else:
                    out[qi, rj] = -1.0

    _KERNELS["jw_cdist_u8"] = _jaro_winkler_cdist_u8
    return _jaro_winkler_cdist_u8


def jaro_winkler_cdist(queries: list[str], refs: list[str]) -> Any | None:
    """Compute all-pairs ASCII (<=64 B) Jaro-Winkler similarity matrix via Nytro."""
    if not queries or not refs:
        return None
    if not (all(s.isascii() and len(s) <= 64 for s in queries) and all(s.isascii() and len(s) <= 64 for s in refs)):
        return None
    fn = _get_jaro_winkler_cdist_u8()
    if fn is None:
        return None
    import numpy as np

    def _pack(strs: list[str]):
        enc = [s.encode("ascii") for s in strs]
        raw = b"".join(enc)
        if not raw:
            raw = b"\x00"
        buf = np.frombuffer(raw, dtype=np.uint8)
        lens = np.array([len(b) for b in enc], dtype=np.int64)
        starts = np.zeros(len(enc), dtype=np.int64)
        if len(enc) > 1:
            np.cumsum(lens[:-1], out=starts[1:])
        return buf, starts, lens

    bq, sq, lq = _pack(queries)
    br, sr, lr = _pack(refs)
    out = np.empty((len(queries), len(refs)), dtype=np.float64)
    fn(bq, sq, lq, br, sr, lr, out, len(queries), len(refs))
    return out
