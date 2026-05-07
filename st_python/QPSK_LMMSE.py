import numpy as np
from scipy.linalg import toeplitz

from .channel_estimation import LS
from .convcode import conv_decoder
from .interleaver import deint1000, int1000
from .math_utils import myToeplitz, ut_sample2mi


def QPSK_LMMSE(
    rx_data,
    ST_training,
    iter_num,
    frame_idx,
    interleave,
    msg,
    deltaNoise,
    h_L,
    algorithm_CE,
    subblock_len,
    xPayload_all,
    DataConvEncInted,
    code_gen,
    codeRate,
    punc,
):
    """Python port of MATLAB QPSK_LMMSE.m (minimal baseline chain)."""
    del algorithm_CE  # Kept for MATLAB signature compatibility.

    rx_data = np.asarray(rx_data, dtype=np.complex128)
    if rx_data.ndim == 1:
        rx_data = rx_data[:, None]

    ST_training = np.asarray(ST_training, dtype=np.complex128)
    if ST_training.ndim == 1:
        ST_training = ST_training[:, None]

    interleave = np.asarray(interleave, dtype=np.int64)
    punc = np.asarray(punc, dtype=np.int64)

    bits_err_bce = np.zeros(iter_num + 1, dtype=np.float64)
    SNR_dB = np.zeros((iter_num + 1, 1), dtype=np.float64)

    block_symbol_len = ST_training.shape[0]
    tx_num = ST_training.shape[1]
    rx_num = rx_data.shape[1]

    if tx_num != 1 or rx_num != 1:
        raise NotImplementedError("This baseline port currently targets tx_num=1, rx_num=1.")

    N1 = h_L
    N2 = 20

    soft_sym = np.zeros((block_symbol_len, tx_num), dtype=np.complex128)

    tx_idx = 0
    block_idx = 0

    for iter_idx in range(iter_num + 1):
        # MATLAB: x_bar = ST_training + soft_sym
        x_bar = ST_training + soft_sym
        vn = 1.0 - np.abs(soft_sym) ** 2

        diction_atom = np.concatenate([x_bar[:, 0], np.zeros(h_L - 1, dtype=np.complex128)])
        diction = toeplitz(diction_atom, np.concatenate([[diction_atom[0]], np.zeros(h_L - 1)]))

        subblock_num = block_symbol_len // subblock_len
        range_CE = np.zeros((subblock_num, 2), dtype=np.int64)
        for subblock_idx in range(subblock_num):
            start = subblock_idx * subblock_len
            end = (subblock_idx + 1) * subblock_len
            range_CE[subblock_idx, :] = [start, end]

        H_hat, _ = LS(rx_data[: diction.shape[0], 0], diction, deltaNoise)
        if H_hat.ndim == 1:
            H_hat_list = H_hat[:, None, None]
        else:
            H_hat_list = H_hat[:, :, None]

        # LMMSE equalization loop
        x_hat = np.zeros(block_symbol_len, dtype=np.complex128)
        Le = np.zeros(block_symbol_len * 2, dtype=np.float64)

        for subblock_idx in range(subblock_num):
            start_idx = range_CE[subblock_idx, 0]
            end_idx = range_CE[subblock_idx, 1]

            H_hat_sub = H_hat_list[:, 0, :]

            row = np.concatenate([H_hat_sub[h_L - 1 :: -1, :].T, np.zeros((rx_num, N1 + N2), dtype=np.complex128)], axis=1)
            col = np.concatenate([H_hat_sub[h_L - 1, :].T, np.zeros((N1 + N2) * rx_num, dtype=np.complex128)])
            H = myToeplitz(col, row)
            s = H @ np.concatenate([np.zeros(N2 + h_L - 1), [1.0], np.zeros(N1)])

            vb = float(np.mean(vn[start_idx:end_idx, 0]))
            fn = np.linalg.solve(deltaNoise * np.eye(rx_num * (N1 + N2 + 1)) + vb * (H @ H.conj().T), s)
            f = fn / (1.0 + (1.0 - vb) * (fn.conj().T @ s))

            mu = f.conj().T @ s
            tmp_ = np.zeros((h_L + block_symbol_len - 1, rx_num), dtype=np.complex128)
            for rx_idx in range(rx_num):
                tmp_[:, rx_idx] = -np.convolve(H_hat_sub[:, rx_idx], x_bar[:, 0])

            tmpMean = np.convolve(tmp_.reshape(-1), np.conj(f[::-1]))
            rx_data_tmp = rx_data.T.reshape(-1)
            tmpRx = np.convolve(rx_data_tmp, np.conj(f[::-1]))

            idx = np.arange(N1, N1 + block_symbol_len)
            x_hat_tmp = mu * soft_sym[:, 0] + tmpRx[idx] + tmpMean[idx]
            x_hat[start_idx:end_idx] = x_hat_tmp[start_idx:end_idx]

            p = H.conj().T @ f
            pp = np.abs(p) ** 2
            tmp1 = np.convolve(vn[:, 0], pp[::-1])
            K = deltaNoise * (f.conj().T @ f)
            Q = K + tmp1[N1 : N1 + block_symbol_len] - vn[:, 0] * (np.abs(mu) ** 2)
            Q = np.real(Q)
            Q = np.maximum(Q, 1e-12)

            xr = np.real(x_hat[start_idx:end_idx])
            xi = np.imag(x_hat[start_idx:end_idx])
            q_seg = Q[start_idx:end_idx]
            scale = np.real(np.sqrt(8.0) * mu)

            Le[2 * start_idx : 2 * end_idx : 2] = scale * xr / q_seg
            Le[2 * start_idx + 1 : 2 * end_idx : 2] = scale * xi / q_seg

        bits_ref = DataConvEncInted[:, block_idx, tx_idx, frame_idx].astype(np.float64)
        exit_a = ut_sample2mi(np.real(Le) * (1.0 - 2.0 * bits_ref))
        _ = exit_a  # kept for parity with MATLAB variable flow

        # Decoder input and depuncture path kept as in MATLAB.
        prate = codeRate * len(code_gen)
        LLR_a = np.zeros(int(len(interleave) * prate), dtype=np.float64)
        LLR_a_punc = deint1000(Le, interleave)
        LLR_a[punc] = LLR_a_punc

        bits_out, LLR_e = conv_decoder(LLR_a, code_gen, 1)

        msg_ref = msg[:, block_idx, tx_idx, frame_idx].astype(np.int64)
        err_bit_cd = int(np.sum(np.abs(msg_ref - bits_out)))
        bits_err_bce[iter_idx] = err_bit_cd

        LLR_e = LLR_e[punc]
        LLR_e = int1000(LLR_e, interleave)

        llr_xn_real = LLR_e[0::2]
        llr_xn_imag = LLR_e[1::2]
        soft_sym[:, 0] = (np.tanh(llr_xn_real / 2.0) + 1j * np.tanh(llr_xn_imag / 2.0)) / np.sqrt(2.0)

        exit_e = ut_sample2mi(np.real(LLR_e) * (1.0 - 2.0 * bits_ref))
        _ = exit_e

        S = np.mean(np.abs(H_hat) ** 2) * h_L
        x_payload_frame = xPayload_all[:, frame_idx, 0]
        N = np.mean(np.abs(rx_data[:, 0] - np.convolve(H_hat, x_payload_frame)) ** 2)
        SNR_dB[iter_idx, 0] = 10.0 * np.log10(np.maximum(S / np.maximum(N, 1e-30), 1e-30))

    return bits_err_bce, SNR_dB
