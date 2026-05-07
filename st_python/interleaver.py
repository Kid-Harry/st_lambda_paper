import numpy as np


def int1000(codedbits: np.ndarray, inter_pos: np.ndarray) -> np.ndarray:
    """MATLAB int1000: interleaved(i) = codedbits(inter_pos(i)).

    Note: `inter_pos` is 0-based in this Python port.
    """
    codedbits = np.asarray(codedbits)
    inter_pos = np.asarray(inter_pos, dtype=np.int64)
    return codedbits[inter_pos]


def deint1000(interleaved: np.ndarray, inter_pos: np.ndarray) -> np.ndarray:
    """MATLAB deint1000: deinterleaved(inter_pos(i)) = interleaved(i).

    Note: `inter_pos` is 0-based in this Python port.
    """
    interleaved = np.asarray(interleaved)
    inter_pos = np.asarray(inter_pos, dtype=np.int64)
    out = np.zeros_like(interleaved)
    out[inter_pos] = interleaved
    return out


def convert2dec(bin_bits: np.ndarray) -> np.ndarray:
    """MATLAB convert2dec for 2 bits per symbol.

    MATLAB code uses bits((2*i):-1:2*i-1), i.e. [bit2, bit1].
    If each pair in Python is [bit1, bit2], decimal = 2*bit2 + bit1.
    """
    bin_bits = np.asarray(bin_bits, dtype=np.int64).reshape(-1)
    if bin_bits.size % 2 != 0:
        raise ValueError("convert2dec expects an even number of bits")
    pairs = bin_bits.reshape(-1, 2)
    dec = 2 * pairs[:, 1] + pairs[:, 0]
    return dec.astype(np.int64)
