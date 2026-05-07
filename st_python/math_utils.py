import numpy as np


def myToeplitz(col: np.ndarray, row: np.ndarray) -> np.ndarray:
    """MATLAB myToeplitz for MIMO channel matrix assembly."""
    col = np.asarray(col)
    row = np.asarray(row)
    step = row.shape[0]
    toeplitz_max = np.zeros((col.shape[0], row.shape[1]), dtype=np.complex128)

    count = 1
    for idx in range(0, col.shape[0], step):
        width = row.shape[1] - count + 1
        if width > 0:
            toeplitz_max[idx : idx + step, count - 1 :] = row[:, :width]
        count += 1
    return toeplitz_max


def ut_sample2mi(data: np.ndarray) -> float:
    """MATLAB ut_sample2mi.m mutual information approximation."""
    data = np.asarray(data).reshape(-1)
    c = np.linspace(-20.0, 20.0, 301)

    # MATLAB hist(data, c) uses c as bin centers.
    dc = c[1] - c[0]
    edges = np.concatenate(([c[0] - dc / 2], (c[:-1] + c[1:]) / 2, [c[-1] + dc / 2]))
    h, _ = np.histogram(data, bins=edges)
    h = h.astype(np.float64)

    mirrored = h[::-1]
    numer = 2.0 * h
    denom = h + mirrored + 1e-30
    inside = np.log(numer / denom + 1e-30)

    num_int = np.trapezoid(h * inside, c)
    den_int = np.trapezoid(h, c)
    if den_int <= 0:
        return 0.0
    return float(num_int / den_int / np.log(2.0))


def qpsk_modulate_gray_pi4(dec_symbols: np.ndarray) -> np.ndarray:
    """QPSK Gray mapping with pi/4 phase offset (MATLAB pskmod equivalent)."""
    dec_symbols = np.asarray(dec_symbols, dtype=np.int64)
    gray = dec_symbols ^ (dec_symbols >> 1)
    return np.exp(1j * (2.0 * np.pi * gray / 4.0 + np.pi / 4.0))
