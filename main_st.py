import argparse
import os
from typing import Callable

# Headless plotting setup (must be before importing pyplot)
PROJECT_DIR = os.path.dirname(os.path.abspath(__file__))
MPLCONFIGDIR = os.path.join(PROJECT_DIR, ".mplconfig")
os.makedirs(MPLCONFIGDIR, exist_ok=True)
os.environ["MPLCONFIGDIR"] = MPLCONFIGDIR

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from st_python.mainST import MainSTConfig, default_st_power_provider, mainST


class STPowerProvider:
    """Interface placeholder for future replacement (e.g., agent/RL policy)."""

    def __call__(self) -> np.ndarray:
        raise NotImplementedError


class ManualSTPowerProvider(STPowerProvider):
    """Current baseline provider: manual sweep over fixed ST_power_list."""

    def __init__(self, st_power_list: np.ndarray):
        self._st_power_list = np.asarray(st_power_list, dtype=np.float64)

    def __call__(self) -> np.ndarray:
        return self._st_power_list


def _parse_st_power_list(text: str) -> np.ndarray:
    values = [float(x.strip()) for x in text.split(",") if x.strip()]
    if not values:
        raise ValueError("Empty ST power list")
    return np.asarray(values, dtype=np.float64)


def build_st_power_provider(args) -> Callable[[], np.ndarray]:
    """Factory to keep ST_power generation as a replaceable interface."""
    if args.st_power_list is not None:
        st_power_list = _parse_st_power_list(args.st_power_list)
        return ManualSTPowerProvider(st_power_list)
    return default_st_power_provider


def main():
    parser = argparse.ArgumentParser(description="MATLAB mainST baseline port (fixed ST_power sweep)")
    parser.add_argument("--frame-num", type=int, default=2, help="Number of frames (MATLAB frame_num)")
    parser.add_argument("--iter-num", type=int, default=3, help="Turbo iterations (MATLAB iter_num)")
    parser.add_argument("--snr-db", type=float, default=11.0, help="SNR in dB")
    parser.add_argument("--code-rate", type=float, default=0.75, help="Convolutional code rate")
    parser.add_argument("--seed", type=int, default=20260506, help="Random seed for reproducibility")
    parser.add_argument(
        "--st-power-list",
        type=str,
        default=None,
        help="Comma-separated ST_power list, e.g. '0.5,1.0,1.5'",
    )
    parser.add_argument(
        "--plot-path",
        type=str,
        default="ber_vs_st_power.png",
        help="Output BER plot path",
    )
    args = parser.parse_args()

    config = MainSTConfig(
        frame_num=args.frame_num,
        iter_num=args.iter_num,
        SNRdB=args.snr_db,
        codeRate=args.code_rate,
    )

    st_power_provider = build_st_power_provider(args)
    result = mainST(config=config, st_power_provider=st_power_provider, rng_seed=args.seed)

    print("ST_power_list:", result.ST_power_list)
    print("BER(iter=0):", result.err_rate_first_iter)
    print("BER(iter=end):", result.err_rate_last_iter)

    plt.figure(figsize=(7, 4.5))
    plt.semilogy(result.ST_power_list, result.err_rate_first_iter, linewidth=1.5, label="iter=0")
    plt.semilogy(result.ST_power_list, result.err_rate_last_iter, linewidth=1.5, label=f"iter={config.iter_num}")
    plt.grid(True, which="both", linestyle="--", alpha=0.4)
    plt.xlabel("ST_power (beta/lambda)")
    plt.ylabel("BER")
    plt.title(
        f"SNR={config.SNRdB} dB, block len=4096, code rate={config.codeRate}, frame_num={config.frame_num}"
    )
    plt.legend()
    plt.tight_layout()
    plt.savefig(args.plot_path, dpi=150)
    print(f"Saved BER plot to: {args.plot_path}")


if __name__ == "__main__":
    main()
