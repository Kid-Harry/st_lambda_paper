import numpy as np


def LS(y: np.ndarray, Q: np.ndarray, var: float):
    """MATLAB LS.m

    h = inv(Q'Q) Q' y
    covar = var * inv(Q'Q)
    """
    y = np.asarray(y)
    Q = np.asarray(Q)
    tmp = np.linalg.inv(Q.conj().T @ Q)
    h = tmp @ Q.conj().T @ y
    covar = var * tmp
    return h, covar
