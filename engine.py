"""Rigid registration with one cached target index per scene."""

from time import perf_counter

import numpy as np
from geometry import apply, dataset, eigen, fit, plane
from scipy.spatial import cKDTree


class Registration:
    def __init__(self, data: dict, o: dict):
        self.data = data
        self.o = o
        self.P = data["P"]
        self.Q = data["Q"]
        self.tree = cKDTree(self.Q)
        self.F = np.eye(4)
        self.status = ""
        self.trace = []
        self.last = None
        self.rank = None
        self.normals = None
        self.match()

    def estimate_normals(self) -> np.ndarray:
        """Smallest principal axis of each local neighborhood."""
        if self.normals is None:
            X = self.Q[self.tree.query(self.Q, k=min(16, len(self.Q)))[1]]
            X = X - X.mean(1, keepdims=True)
            w, V = np.linalg.eigh(X.transpose(0, 2, 1) @ X)
            self.normals = V[:, :, 0].copy()
            self.normals[w[:, 1] <= w[:, 2] * 1e-8] = 0
        return self.normals

    def match(self) -> None:
        self.current = apply(self.F, self.P)
        method = self.o["method"]
        if method == 0:
            ids = self.data["ids"]
            i = (
                np.flatnonzero(ids < len(self.Q))
                if self.data["paired"]
                else np.array([], int)
            )
            j = ids[i]
        else:
            dist, nearest = self.tree.query(self.current)
            i = np.flatnonzero(dist <= self.o["gate"])
            if method == 3 and len(i):
                i = i[dist[i].argsort()]
                cutoff = 2.5 * dist[i[len(i) // 2]] + 1e-10
                i = i[: max(3, int(np.ceil(0.85 * len(i))))]
                i = i[dist[i] <= cutoff]
            j = nearest[i]
        self.p = self.current[i]
        self.q = self.Q[j]
        self.j = j
        self.trace.append(
            np.sqrt(((self.p - self.q) ** 2).sum() / len(i)) if len(i) else None
        )

    def step(self) -> None:
        """Compose a left correction and refresh correspondences."""
        if self.status:
            return
        m = self.o["method"]
        if len(self.p) < 3:
            self.status = (
                "Confirm paired row order"
                if m == 0 and not self.data["paired"]
                else "Too few matches"
            )
            return
        K = self.last = fit(self.p, self.q)
        if K["rank"] < 2:
            self.status = "Degenerate geometry"
            return
        R, t = K["R"], K["t"]
        if m == 2:
            R, t, self.rank = plane(self.p, self.q, self.estimate_normals()[self.j])
            if not self.rank:
                self.status = "Normals unavailable"
                return
        delta = np.eye(4)
        delta[:3, :3] = R
        delta[:3, 3] = t
        self.F = delta @ self.F
        self.match()
        if len(self.p) < 3:
            self.status = "Lost matches"
        elif m == 0:
            self.status = "Solved"
        elif abs(self.trace[-1] - self.trace[-2]) < self.o["tol"]:
            self.status = "Converged"
        elif len(self.trace) > self.o["max"]:
            self.status = "Iteration limit"

    def metrics(self) -> dict:
        G = self.data["truth"]
        errors = [None, None]
        paired = None
        if G is not None:
            angle = (np.trace(self.F[:3, :3] @ G[:3, :3].T) - 1) / 2
            errors = [
                np.rad2deg(np.arccos(np.clip(angle, -1, 1))),
                np.linalg.norm(self.F[:3, 3] - G[:3, 3]),
            ]
            ids = self.data["ids"]
            paired = np.sqrt(
                np.mean(((self.current[: len(ids)] - self.Q[ids]) ** 2).sum(1))
            )
        return {
            "errors": errors,
            "pairedRMSE": paired,
            "status": self.status,
            "trace": self.trace,
            "iter": len(self.trace) - 1,
        }

    def snapshot(self, initial: bool) -> dict:
        stride = max(1, int(np.ceil(len(self.p) / 150)))
        result = dict(
            **self.metrics(),
            F={"R": self.F[:3, :3], "t": self.F[:3, 3]},
            homogeneous=self.F,
            det=np.linalg.det(self.F[:3, :3]),
            planeRank=self.rank,
            last=self.last,
            proposed=fit(self.p, self.q)
            if self.last is None and len(self.p) >= 3
            else None,
            pairs=[
                {"p": p, "q": q} for p, q in zip(self.p[::stride], self.q[::stride])
            ],
            count=len(self.p),
            current=self.current,
            axes=eigen(self.current),
        )
        if initial:
            result["scene"] = {
                "P": self.P,
                "Q": self.Q,
                "normals": self.estimate_normals(),
                "source": eigen(self.P),
                "target": eigen(self.Q),
            }
        return result


class Session:
    """Keep imported vertices and the current target index local to one connection."""

    def __init__(self):
        self.imports = {}

    def handle(self, msg: dict) -> dict:
        action = msg["action"]
        if "imports" in msg:
            self.imports = msg["imports"]
        if "paired" in msg:
            self.imports["paired"] = msg["paired"]
        if action == "trial":
            i = msg["i"]
            method = msg["method"]
            if method == 0:
                self.o = {
                    **msg["o"],
                    **[
                        {},
                        {"noise": 0.04},
                        {"outliers": 30},
                        {"overlap": 55},
                        {"angles": [0, 0, 40]},
                    ][i],
                }
                self.data = dataset(self.o, self.imports)
            start = perf_counter()
            run = Registration(self.data, dict(self.o, method=method))
            while not run.status:
                run.step()
            return dict(
                i=i, method=method, ms=(perf_counter() - start) * 1000, **run.metrics()
            )
        if action == "reset":
            self.run = Registration(dataset(msg["o"], self.imports), msg["o"])
        else:
            self.run.step()
        return self.run.snapshot(action == "reset")
