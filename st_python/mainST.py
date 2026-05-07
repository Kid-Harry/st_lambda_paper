from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np

from .QPSK_LMMSE import QPSK_LMMSE
from .simulateDataGen import simulateDataGen


@dataclass
class MainSTConfig:
    tx_num: int = 1
    block_num: int = 1
    frame_num: int = 10
    codeRate: float = 3 / 4
    SNRdB: float = 11.0
    iter_num: int = 30
    h_L: int = 120
    flag_channel: int = 3
    flag_noise: int = 2


@dataclass
class SingleSTPowerResult:
    ST_power: float
    bits_err_lmmse: np.ndarray
    err_rate_bce_lmmmse: np.ndarray
    SNR_dB_all: np.ndarray


@dataclass
class MainSTResult:
    ST_power_list: np.ndarray
    err_mat_all: np.ndarray
    err_rate_first_iter: np.ndarray
    err_rate_last_iter: np.ndarray


def default_st_power_provider() -> np.ndarray:
    """Default MATLAB-compatible ST_power list: 0.1:0.1:2.2"""
    return np.round(np.arange(0.1, 2.2 + 1e-12, 0.1), 10)


def evaluate_single_st_power(
    config: MainSTConfig,
    ST_power: float,
    rng_seed: Optional[int] = None,
    rng: Optional[np.random.Generator] = None,
) -> SingleSTPowerResult:
    """Run one full baseline evaluation for a single ST_power value."""
    if rng is None:
        rng = np.random.default_rng(rng_seed)

    bits_err_lmmse = np.zeros((config.iter_num + 1, config.frame_num), dtype=np.float64)
    SNR_dB_all = np.zeros((config.iter_num + 1, config.frame_num), dtype=np.float64)

    # MATLAB mainST generates data once at frame 1 and reuses across frames.
    (
        xPayload_all,
        xPayload_all_tx,
        msg,
        ST_training,
        interleave,
        block_bit_len,
        DataConvEncInted,
        code_gen,
        block_symbol_len,
        punc,
        codeRate_eff,
    ) = simulateDataGen(
        config.tx_num,
        config.block_num,
        config.frame_num,
        ST_power,
        config.codeRate,
        rng=rng,
    )

    for frame_idx in range(config.frame_num):
        # MATLAB default path: synthetic random complex channel (flag_channel = 3).
        if config.flag_channel == 3:
            h = rng.normal(size=config.h_L) + 1j * rng.normal(size=config.h_L)
            rx_data = np.convolve(xPayload_all_tx[:, frame_idx, 0], h)
        elif config.flag_channel == 1:
            h = np.array(
                [
                    0.044,
                    0.064,
                    0.127,
                    0.295,
                    0.641,
                    0.432,
                    0.162,
                    0.129,
                    0.121,
                    0.257,
                    0.361,
                    0.194,
                    0.075,
                    0.030,
                    -0.00929,
                    -0.0722,
                    -0.100,
                    -0.04,
                    -0.0076,
                    0.0038,
                    0.0153,
                    0.0384,
                ],
                dtype=np.complex128,
            )
            rx_data = np.convolve(xPayload_all_tx[:, frame_idx, 0], h)
        else:
            raise NotImplementedError("Minimal baseline currently supports flag_channel in {1, 3}.")

        SNR = 10 ** (config.SNRdB / 10.0)
        if config.flag_noise == 2:
            noise = rng.normal(size=rx_data.shape[0]) + 1j * rng.normal(size=rx_data.shape[0])
            sig_var = np.mean(np.abs(rx_data) ** 2)
            deltaNoise = np.mean(np.abs(noise) ** 2)
            noise = noise * np.sqrt(sig_var / deltaNoise / SNR) / np.sqrt(2.0)
            deltaNoise = np.mean(np.abs(noise) ** 2)
            rx_data_noise = rx_data + noise
        else:
            raise NotImplementedError("Minimal baseline currently keeps MATLAB flag_noise=2 path.")

        bits_err, snr_db = QPSK_LMMSE(
            rx_data_noise,
            ST_training,
            config.iter_num,
            frame_idx,
            interleave,
            msg,
            float(deltaNoise),
            config.h_L,
            "LS",
            block_symbol_len,
            xPayload_all,
            DataConvEncInted,
            code_gen,
            codeRate_eff,
            punc,
        )
        bits_err_lmmse[:, frame_idx] = bits_err
        SNR_dB_all[:, frame_idx] = np.asarray(snr_db).reshape(-1)

    err_rate_bce_lmmmse = np.sum(bits_err_lmmse, axis=1) / (
        config.frame_num * config.tx_num * block_bit_len * config.block_num
    )

    return SingleSTPowerResult(
        ST_power=float(ST_power),
        bits_err_lmmse=bits_err_lmmse,
        err_rate_bce_lmmmse=err_rate_bce_lmmmse,
        SNR_dB_all=SNR_dB_all,
    )


def mainST(
    config: MainSTConfig,
    st_power_provider: Optional[Callable[[], np.ndarray]] = None,
    rng_seed: Optional[int] = None,
) -> MainSTResult:
    """Python port of MATLAB mainST.m for the minimal baseline chain."""
    rng = np.random.default_rng(rng_seed)

    if st_power_provider is None:
        ST_power_list = default_st_power_provider()
    else:
        ST_power_list = np.asarray(st_power_provider(), dtype=np.float64)

    err_mat_all = np.zeros((config.iter_num + 1, len(ST_power_list)), dtype=np.float64)

    for ST_power_idx, ST_power in enumerate(ST_power_list):
        single_result = evaluate_single_st_power(config=config, ST_power=float(ST_power), rng=rng)
        err_mat_all[:, ST_power_idx] = single_result.err_rate_bce_lmmmse

    return MainSTResult(
        ST_power_list=ST_power_list,
        err_mat_all=err_mat_all,
        err_rate_first_iter=err_mat_all[0, :],
        err_rate_last_iter=err_mat_all[-1, :],
    )
