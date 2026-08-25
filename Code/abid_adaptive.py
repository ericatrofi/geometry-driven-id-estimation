"""
Versione pulita di abid_code.py (il riferimento degli autori), senza
lo script demo/plotly in fondo che romperebbe l'import da reticulate.
Unica modifica: abids() accetta k sia scalare (stesso k per tutti i
punti, comportamento originale) sia array (un k diverso per punto,
per l'algoritmo k-adattivo) -- k[i] al posto di k nel loop.
"""
import numpy as np


def abid(X, i, k, idx=None, raw=False):
    if type(k) in [int, np.int32, np.int64]:
        if idx is None:
            nn = np.argsort(np.linalg.norm(X - X[i], axis=1))[1:k + 1]
        else:
            nn = idx.query(X[i], k + 1)[1][1:k + 1]
    elif type(k) in [float, np.float32, np.float64]:
        if idx is None:
            nn = np.where(np.linalg.norm(X - X[i], axis=1) < k)[0]
        else:
            nn = idx.query_ball_point(X[i], k)
    neighbors = X[nn] - X[i]
    neighbor_norms = np.linalg.norm(neighbors, axis=1)
    neighbors = neighbors[neighbor_norms > 0] / neighbor_norms[neighbor_norms > 0][:, None]
    k_actual = neighbors.shape[0]
    if neighbors.shape[0] <= neighbors.shape[1]:
        cosines = neighbors.dot(neighbors.T)
        ssq_eigvals = np.sum(np.square(cosines))
    else:
        mat = neighbors.T.dot(neighbors)
        ssq_eigvals = np.sum(np.square(mat))
    if raw:
        return (k_actual ** 2 - k_actual) / (ssq_eigvals - k_actual)
    else:
        return k_actual ** 2 / ssq_eigvals


def abids(X, k, idx=None, raw=False):
    """
    k: int/float (stesso k per tutti i punti) OPPURE array-like di
    lunghezza X.shape[0] (un k per punto, per l'adattivo).
    """
    k_is_vector = hasattr(k, "__len__")
    return np.array([
        abid(X, i, (k[i] if k_is_vector else k), idx=idx, raw=raw)
        for i in range(X.shape[0])
    ])
