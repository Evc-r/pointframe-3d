"""Seeded surfaces and rigid geometry. Points are rows, transforms act on columns."""

from math import cos, log, pi, sin, sqrt

import numpy as np
from numpy.linalg import norm


def rotation(w: np.ndarray) -> np.ndarray:
    """Rodrigues exponential of a rotation vector."""
    a = norm(w)
    if a == 0:
        return np.eye(3)
    x, y, z = w / a
    K = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + sin(a) * K + (1 - cos(a)) * K @ K


def pose(points: np.ndarray, angles: list, offset: list) -> np.ndarray:
    F = np.eye(4)
    for axis, angle in zip(np.eye(3), angles):
        F[:3, :3] = rotation(axis * np.deg2rad(angle)) @ F[:3, :3]
    center = points.mean(0)
    F[:3, 3] = center - F[:3, :3] @ center + offset
    return F


def apply(F: np.ndarray, P: np.ndarray) -> np.ndarray:
    return P @ F[:3, :3].T + F[:3, 3]


def dataset(o: dict, imports: dict) -> dict:
    """Keep the original LCG draw order, including Box-Muller pairs."""
    seed = 17

    def rand() -> float:
        nonlocal seed
        seed = (1664525 * seed + 1013904223) % 2**32
        return seed / 2**32

    def shape() -> list:
        a = rand() * 2 * pi
        z = 2 * rand() - 1
        r = sqrt(1 - z * z)
        x, y = r * cos(a), r * sin(a)
        if o["shape"] == "Ellipsoid":
            return [x, 0.65 * y, 0.42 * z]
        if o["shape"] == "Box":
            p = [rand() * 2 - 1 for _ in range(3)]
            i = int(3 * rand())
            p[i] = -1 if rand() < 0.5 else 1
            return [p[0], p[1] * 0.72, p[2] * 0.47]
        if o["shape"] == "Torus":
            b = rand() * 2 * pi
            t = 0.78 + 0.24 * cos(b)
            return [t * cos(a), t * sin(a), 0.24 * sin(b)]
        part = rand()
        if part < 0.45:
            return [1.42 * z, 0.19 * x, 0.19 * y]
        if part < 0.81:
            return [
                0.14 + 0.33 * x - 0.36 * abs(z),
                1.35 * z,
                0.056 * y + 0.09 * abs(z),
            ]
        if part < 0.94:
            return [-1.07 + 0.2 * x, 0.56 * z, 0.045 * y + 0.09]
        return [-1.04 + 0.17 * x - 0.19 * z, 0.043 * y, 0.24 + 0.34 * z]

    count = int(o["count"])
    if not 3 <= count <= 6000:
        raise ValueError("Invalid density")

    def sample(p: list) -> np.ndarray:
        n = min(count, len(p))
        return np.asarray(p, float)[np.arange(n) * len(p) // n]

    Q = (
        sample(imports["target"])
        if imports.get("target")
        else np.array([shape() for _ in range(count)])
    )
    independent = bool(imports.get("source"))
    base = sample(imports["source"]) if independent else Q
    F = pose(base, o["angles"], o["offset"])
    G = pose(Q, o.get("targetAngles", []), o.get("targetOffset", [0] * 3))
    ids = np.argsort(base[:, 0], kind="stable")[
        : max(3, int(len(base) * o["overlap"] / 100 + 0.5))
    ]
    P = apply(F, base[ids])
    P += o["noise"] * np.array(
        [sqrt(-2 * log(1 - rand())) * cos(6.283185 * rand()) for _ in range(P.size)]
    ).reshape(P.shape)
    n = int(0.5 + len(P) * o["outliers"] / (100 - o["outliers"]))
    if n:
        P = np.vstack(
            (
                P,
                apply(F, base.mean(0))
                + np.array([rand() * 3.6 - 1.8 for _ in range(3 * n)]).reshape(n, 3),
            )
        )
    inv = np.eye(4)
    inv[:3, :3] = F[:3, :3].T
    inv[:3, 3] = -inv[:3, :3] @ F[:3, 3]
    return {
        "P": P,
        "Q": apply(G, Q),
        "ids": ids,
        "truth": None if independent else G @ inv,
        "paired": not independent or imports.get("paired", False),
    }


def jacobi(A: np.ndarray) -> tuple:
    """Symmetric plane rotations, accumulating the right-hand eigenvectors."""
    D = A.copy()
    V = np.eye(len(D))
    upper = np.triu_indices(len(D), 1)
    for _ in range(100):
        i = np.argmax(abs(D[upper]))
        p, q = upper[0][i], upper[1][i]
        if abs(D[p, q]) <= 1e-14 * max(1e-30, max(abs(D.diagonal()))):
            break
        angle = 0.5 * np.arctan2(2 * D[p, q], D[p, p] - D[q, q])
        J = np.eye(len(D))
        J[p, p] = J[q, q] = cos(angle)
        J[q, p] = sin(angle)
        J[p, q] = -J[q, p]
        D = J.T @ D @ J
        V = V @ J
    order = np.argsort(D.diagonal())
    return D.diagonal()[order], V[:, order]


def eigen(P: np.ndarray) -> dict:
    X = P - P.mean(0)
    values, V = jacobi(X.T @ X / len(X))
    return {"values": values[::-1], "vectors": V.T[::-1], "center": P.mean(0)}


def fit(P: np.ndarray, Q: np.ndarray) -> dict:
    """Kabsch via the eigenvectors of HᵀH and orthogonal completion."""
    a = P.mean(0)
    b = Q.mean(0)
    H = (P - a).T @ (Q - b) / len(P)
    V = jacobi(H.T @ H)[1][:, ::-1]
    cols = H @ V
    s = norm(cols, axis=0)
    rank = int(sum(s > s[0] * 1e-8))
    U = np.zeros((3, 3))
    for i in range(3):
        reject = np.eye(3) - U @ U.T
        v = (
            reject @ cols[:, i]
            if i < rank
            else reject[:, norm(reject, axis=0).argmax()]
        )
        U[:, i] = v / norm(v)
    flip = bool(np.linalg.det(V @ U.T) < 0)
    R = V @ np.diag([1, 1, -1 if flip else 1]) @ U.T
    return {
        "a": a,
        "b": b,
        "H": H,
        "U": U,
        "s": s,
        "vt": V.T,
        "rank": rank,
        "flip": flip,
        "R": R,
        "t": b - R @ a,
    }


def plane(P: np.ndarray, Q: np.ndarray, N: np.ndarray) -> tuple:
    """Spectral solution of the linearized point-to-plane residual."""
    a = P.mean(0)
    A = np.column_stack((np.cross(P - a, N), N))
    b = ((Q - P) * N).sum(1)
    values, V = jacobi(A.T @ A)
    mask = values > values[-1] * 1e-8
    W = V[:, mask]
    x = W @ ((W.T @ (A.T @ b)) / (values[mask] + values[-1] * 1e-9))
    R = rotation(x[:3] * min(1, 0.35 / (norm(x[:3]) or 1)))
    return R, a - R @ a + x[3:], int(mask.sum())
