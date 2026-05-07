import math
from typing import Optional

import numpy as np

from .convcode import conv_encoder
from .interleaver import int1000, convert2dec
from .math_utils import qpsk_modulate_gray_pi4


def _build_code_config(codeRate: float, Nc: int):
    if np.isclose(codeRate, 1 / 2):
        code_gen = [5, 7]
        prate = 1.0
        punc = np.arange(1, Nc + 1)
    elif np.isclose(codeRate, 1 / 4):
        code_gen = [3, 5, 5, 7]
        prate = 1.0
        punc = np.arange(1, Nc + 1)
    elif np.isclose(codeRate, 1 / 8):
        code_gen = [7, 7, 3, 3, 3, 5, 5, 7]
        prate = 1.0
        punc = np.arange(1, Nc + 1)
    elif np.isclose(codeRate, 3 / 4):
        code_gen = [5, 7]
        prate = 6 / 4
        punc = np.sort(
            np.concatenate(
                [np.arange(1, int(Nc * prate) + 1, 2), np.arange(2, int(Nc * prate) + 1, 6)]
            )
        )
    elif np.isclose(codeRate, 7 / 8):
        code_gen = [5, 7]
        prate = 14 / 8
        punc = np.sort(
            np.concatenate(
                [np.arange(1, int(Nc * prate) + 1, 2), np.arange(2, int(Nc * prate) + 1, 14)]
            )
        )
    else:
        raise ValueError(f"Unsupported codeRate: {codeRate}")

    gen_len = max(len(np.binary_repr(g)) for g in code_gen)
    true_code_rate = prate / len(code_gen)
    nConvEncTail = gen_len - 1
    Nb = int(Nc * true_code_rate - nConvEncTail)

    # MATLAB indices are 1-based; Python uses 0-based.
    punc_py = punc.astype(np.int64) - 1

    return code_gen, true_code_rate, Nb, punc_py


def simulateDataGen(
    tx_num: int,
    block_num: int,
    frame_num: int,
    ST_power: float,
    codeRate: float,
    rng: Optional[np.random.Generator] = None,
):
    """Python port of MATLAB simulateDataGen.m (minimal main-chain version)."""
    if rng is None:
        rng = np.random.default_rng()

    bitsPerSymbol = 2
    ST_len = 4096
    block_symbol_len = 4096
    block_symbol_len = math.ceil(block_symbol_len / ST_len) * ST_len
    Nc = block_symbol_len * bitsPerSymbol

    code_gen, codeRate_eff, Nb, punc = _build_code_config(codeRate, Nc)

    # Random source bits: shape (frame_num*Nb, tx_num)
    data_bits = (rng.random((frame_num * Nb, tx_num)) > 0.5).astype(np.int64)

    # ST training sequence (same construction as MATLAB).
    k = np.arange(ST_len)
    ST_training = np.exp(1j * np.pi / ST_len * (k**2))
    ST_training = np.tile(ST_training, int(math.ceil(block_symbol_len / ST_len)))
    ST_training = (ST_training * ST_power).astype(np.complex128)
    ST_training = ST_training.reshape(-1, 1)

    interleave = rng.permutation(Nc).astype(np.int64)

    msg = np.zeros((Nb, block_num, tx_num, frame_num), dtype=np.int64)
    DataConvEncInted = np.zeros((Nc, block_num, tx_num, frame_num), dtype=np.int64)

    xPayload_all = np.zeros((block_symbol_len, frame_num, tx_num), dtype=np.complex128)
    xPayload_all_tx = np.zeros((block_symbol_len, frame_num, tx_num), dtype=np.complex128)

    for tx_idx in range(tx_num):
        for frame_idx in range(frame_num):
            for block_idx in range(block_num):
                start = Nb * (block_num * frame_idx + block_idx)
                stop = start + Nb
                msg_block = data_bits[start:stop, tx_idx]
                msg[:, block_idx, tx_idx, frame_idx] = msg_block

                DataConvEnc = conv_encoder(msg_block.astype(np.float64), code_gen, 1)
                DataConvEnc_punc = DataConvEnc[punc]
                inter_bits = int1000(DataConvEnc_punc, interleave)
                DataConvEncInted[:, block_idx, tx_idx, frame_idx] = inter_bits

                DataConvEncDec = convert2dec(inter_bits)
                xPayload = qpsk_modulate_gray_pi4(DataConvEncDec)

                xPayload_all[:, frame_idx, tx_idx] = xPayload
                xPayload_all_tx[:, frame_idx, tx_idx] = xPayload + ST_training[:, 0]

    return (
        xPayload_all,
        xPayload_all_tx,
        msg,
        ST_training,
        interleave,
        Nb,
        DataConvEncInted,
        code_gen,
        block_symbol_len,
        punc,
        codeRate_eff,
    )
