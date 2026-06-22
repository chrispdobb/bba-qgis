import numpy as np

def vecdot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    assert a.shape[-1] == b.shape[-1]
    return (a[...,None,:] @ b[...,:,None])[...,0,0]

def matvec(mat: np.ndarray, vec: np.ndarray) -> np.ndarray:
    assert mat.shape[-1] == vec.shape[-1]
    return (mat @ vec[...,None])[...,0]
