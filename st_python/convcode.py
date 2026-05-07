import numpy as np
from scipy.special import logsumexp


def _generator_taps(code_gen):
    code_gen = np.asarray(code_gen, dtype=np.int64).tolist()
    constraint_len = max(len(np.binary_repr(g)) for g in code_gen)
    taps = []
    for g in code_gen:
        b = np.binary_repr(g, width=constraint_len)
        taps.append(np.array([int(ch) for ch in b], dtype=np.int64))
    return np.asarray(taps, dtype=np.int64), constraint_len


def conv_encoder(msg_bits: np.ndarray, code_gen, terminated: int = 1) -> np.ndarray:
    """Convolutional encoder compatible with MATLAB conv_encoder usage.

    Returns encoded bits in time-major order:
    [c0(k0), c1(k0), ..., cN(k0), c0(k1), ...].
    """
    msg_bits = np.asarray(msg_bits, dtype=np.int64).reshape(-1)
    taps, constraint_len = _generator_taps(code_gen)
    mem = constraint_len - 1

    if terminated:
        input_bits = np.concatenate([msg_bits, np.zeros(mem, dtype=np.int64)])
    else:
        input_bits = msg_bits.copy()

    state = np.zeros(mem, dtype=np.int64)
    outputs = []
    for u in input_bits:
        reg = np.concatenate(([u], state))
        out_bits = (taps @ reg) % 2
        outputs.append(out_bits)
        if mem > 0:
            state = np.concatenate(([u], state[:-1]))

    return np.asarray(outputs, dtype=np.int64).reshape(-1)


def _state_to_bits(state: int, mem: int) -> np.ndarray:
    if mem == 0:
        return np.zeros(0, dtype=np.int64)
    b = np.binary_repr(state, width=mem)
    return np.array([int(ch) for ch in b], dtype=np.int64)


def _bits_to_state(bits: np.ndarray) -> int:
    if bits.size == 0:
        return 0
    out = 0
    for bit in bits:
        out = (out << 1) | int(bit)
    return out


def _build_trellis(code_gen):
    taps, constraint_len = _generator_taps(code_gen)
    mem = constraint_len - 1
    n_out = taps.shape[0]
    n_states = 2**mem

    next_state = np.zeros((n_states, 2), dtype=np.int64)
    out_bits = np.zeros((n_states, 2, n_out), dtype=np.int64)

    for s in range(n_states):
        state_bits = _state_to_bits(s, mem)
        for u in (0, 1):
            reg = np.concatenate(([u], state_bits))
            out = (taps @ reg) % 2
            next_bits = np.concatenate(([u], state_bits[:-1])) if mem > 0 else np.zeros(0, dtype=np.int64)
            ns = _bits_to_state(next_bits)
            next_state[s, u] = ns
            out_bits[s, u, :] = out

    return next_state, out_bits, mem


def conv_decoder(llr_a: np.ndarray, code_gen, terminated: int = 1):
    """BCJR MAP decoder replacing MATLAB conv_decoder mex interface.

    Inputs:
    - llr_a: coded-bit LLRs in encoder output order (length = T*n_out).
      Convention: LLR = log(P(bit=0)/P(bit=1)).
    Returns:
    - bits_out: estimated information bits (tail removed when terminated=1)
    - llr_e: posterior coded-bit LLRs (same length/order as llr_a)
    """
    llr_a = np.asarray(llr_a, dtype=np.float64).reshape(-1)

    next_state, out_bits, mem = _build_trellis(code_gen)
    n_states = next_state.shape[0]
    n_out = out_bits.shape[2]

    if llr_a.size % n_out != 0:
        raise ValueError("llr_a length must be a multiple of number of output bits")

    T = llr_a.size // n_out
    llr_mat = llr_a.reshape(T, n_out)

    # gamma[k, s, u] branch metric.
    gamma = np.empty((T, n_states, 2), dtype=np.float64)
    signs = 1 - 2 * out_bits  # 0 -> +1, 1 -> -1
    for u in (0, 1):
        # shape: (T, n_states)
        gamma[:, :, u] = 0.5 * (llr_mat @ signs[:, u, :].T)

    neg_inf = -1e30

    alpha = np.full((T + 1, n_states), neg_inf, dtype=np.float64)
    alpha[0, 0] = 0.0  # encoder starts from all-zero state

    for k in range(T):
        for ns in range(n_states):
            # gather incoming metrics
            vals = []
            for s in range(n_states):
                for u in (0, 1):
                    if next_state[s, u] == ns:
                        vals.append(alpha[k, s] + gamma[k, s, u])
            alpha[k + 1, ns] = logsumexp(vals) if vals else neg_inf

    beta = np.full((T + 1, n_states), neg_inf, dtype=np.float64)
    if terminated:
        beta[T, 0] = 0.0  # trellis terminates at zero state
    else:
        beta[T, :] = 0.0

    for k in range(T - 1, -1, -1):
        for s in range(n_states):
            vals = [gamma[k, s, u] + beta[k + 1, next_state[s, u]] for u in (0, 1)]
            beta[k, s] = logsumexp(vals)

    # Information-bit APP LLRs and hard decisions.
    llr_u = np.zeros(T, dtype=np.float64)
    for k in range(T):
        vals0 = []
        vals1 = []
        for s in range(n_states):
            for u in (0, 1):
                metric = alpha[k, s] + gamma[k, s, u] + beta[k + 1, next_state[s, u]]
                if u == 0:
                    vals0.append(metric)
                else:
                    vals1.append(metric)
        llr_u[k] = logsumexp(vals0) - logsumexp(vals1)  # log P(u=0)/P(u=1)

    # Coded-bit APP LLRs.
    llr_c = np.zeros((T, n_out), dtype=np.float64)
    for k in range(T):
        for j in range(n_out):
            vals0 = []
            vals1 = []
            for s in range(n_states):
                for u in (0, 1):
                    bit = out_bits[s, u, j]
                    metric = alpha[k, s] + gamma[k, s, u] + beta[k + 1, next_state[s, u]]
                    if bit == 0:
                        vals0.append(metric)
                    else:
                        vals1.append(metric)
            llr_c[k, j] = logsumexp(vals0) - logsumexp(vals1)

    if terminated and mem > 0:
        bits_out = (llr_u[: T - mem] < 0).astype(np.int64)
    else:
        bits_out = (llr_u < 0).astype(np.int64)

    llr_e = llr_c.reshape(-1)
    return bits_out, llr_e
