# BASELINE STATUS

## 1) Current Project Directory
`/Users/kid/Desktop/ST_optimizing/st_lambda_paper`

## 2) Current Minimal Main Chain
`main_st.py` -> `st_python/mainST.py` -> `st_python/simulateDataGen.py` -> `st_python/QPSK_LMMSE.py`

## 3) Core MATLAB Files Migrated
- `mainST.m` -> `st_python/mainST.py` (entry orchestrated by `main_st.py`)
- `simulateDataGen.m` -> `st_python/simulateDataGen.py`
- `QPSK_LMMSE.m` -> `st_python/QPSK_LMMSE.py`

Supporting minimal dependencies migrated for this chain:
- `int1000.m`, `deint1000.m`, `convert2dec.m` -> `st_python/interleaver.py`
- `LS.m` -> `st_python/channel_estimation.py`
- `myToeplitz.m`, `ut_sample2mi.m` (+ QPSK mapping helper) -> `st_python/math_utils.py`
- `conv_encoder.mexw64`, `conv_decoder.mexw64` (Python replacement) -> `st_python/convcode.py`

## 4) Current Known Limitations
- `st_python/convcode.py` is **minimal usable** for baseline and not yet bit-level matched to MATLAB mex outputs.
- `QPSK_LMMSE` baseline path is constrained to `tx_num=1`, `rx_num=1`.
- Channel estimation path is fixed to LS in current baseline flow.
- Only minimal main-chain verification path is frozen; non-main branches (EXIT/predict/TDM and other historical branches) are intentionally not migrated in this stage.

## 5) Current Minimal Run Command
```bash
python3 /Users/kid/Desktop/ST_optimizing/st_lambda_paper/main_st.py \
  --frame-num 1 --iter-num 1 --st-power-list 0.5,1.0 --seed 123 \
  --plot-path /Users/kid/Desktop/ST_optimizing/st_lambda_paper/ber_test_headless.png
```

## 6) Current Result Figure Output Method
- Headless plotting is enforced in `main_st.py`.
- Matplotlib backend is forced to `Agg`.
- `MPLCONFIGDIR` is directed to project-local `.mplconfig`.
- Figure is saved with `plt.savefig(...)` (no GUI window).
