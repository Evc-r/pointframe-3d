"""Reference traces, analytical rigid poses and degenerate geometry."""

import json
from pathlib import Path

import numpy as np
import pytest
from engine import Registration
from geometry import apply, dataset, eigen, fit, plane
from numpy.testing import assert_allclose as close

o = json.loads(Path("settings.json").read_text())["o"]
ref = json.loads(Path("reference.json").read_text())


def run(opts: dict, imports: dict | None = None) -> Registration:
    r = Registration(dataset(opts, imports or {}), opts)
    while not r.status:
        r.step()
    return r


@pytest.mark.parametrize("i", range(4))
def test_trace(i):
    r = run(dict(o, method=i))
    close(r.trace, ref[i]["trace"], atol=1e-8)
    assert r.status == ref[i]["status"]
    close(r.metrics()["errors"], ref[i]["errors"], atol=1e-6)


@pytest.mark.parametrize("i", range(4))
def test_recovery(i):
    r = run(dict(o, method=i, noise=0, outliers=0, overlap=100))
    close(r.F, r.data["truth"], atol=1e-5)


@pytest.mark.parametrize("shape", ["Box", "Aircraft", "Ellipsoid", "Torus"])
def test_dual_pose(shape):
    d = dataset(
        dict(
            o,
            shape=shape,
            noise=0,
            outliers=0,
            targetAngles=[20, 10, -3],
            targetOffset=[0.3, 0, 0.2],
        ),
        {},
    )
    close(apply(d["truth"], d["P"]), d["Q"][d["ids"]], atol=1e-10)


def test_reflection():
    P = dataset(o, {})["Q"]
    k = fit(P, P * [-1, 1, 1])
    assert k["flip"]
    close(np.linalg.det(k["R"]), 1)
    close((k["U"] * k["s"]) @ k["vt"], k["H"], atol=1e-10)
    close(k["U"].T @ k["U"], np.eye(3), atol=1e-10)


def test_nearest_normals():
    Q = [[i, j, 0] for i in range(8) for j in range(8)]
    r = Registration(dataset(o, {"target": Q}), o)
    close(abs(r.estimate_normals()[:, 2]), 1)
    close(
        r.tree.query([1, 1, 0], 16)[0],
        np.sort(np.linalg.norm(r.Q - [1, 1, 0], axis=1))[:16],
    )
    close(eigen(r.Q)["center"], [3.5, 3.5, 0])
    _, t, rank = plane(r.Q, r.Q + [1, 1, 1], r.estimate_normals())
    close(t, [0, 0, 1], atol=1e-7)
    assert rank == 3


def test_degenerate():
    assert (
        run(dict(o, method=0), {"target": [[i, 0, 0] for i in range(10)]}).status
        == "Degenerate geometry"
    )
    assert run(dict(o, method=1, gate=0)).status == "Too few matches"
    assert (
        run(dict(o, method=0), {"source": np.eye(3).tolist()}).status
        == "Confirm paired row order"
    )


def test_robust():
    assert (
        run(dict(o, method=3, outliers=30, overlap=75)).metrics()["pairedRMSE"] < 0.01
    )


def exercise(ws):
    ws.send_json({"action": "reset", "o": dict(o, method=1), "imports": {}})
    assert len(ws.receive_json()["scene"]["Q"]) == 1200
    ws.send_json({"action": "step"})
    assert ws.receive_json()["iter"] == 1


def test_channel():
    from fastapi.testclient import TestClient
    from server import app

    with TestClient(app) as client:
        assert client.get("/").status_code == 200
        assert "const config=" in client.get("/client.js").text
        assert client.get("/server.py").status_code == 404
        with client.websocket_connect("/ws") as ws:
            exercise(ws)


@pytest.mark.parametrize("i", range(5))
def test_experiment(i):
    from engine import Session

    session = Session()
    for method in range(4):
        data = session.handle(
            {"action": "trial", "o": o, "i": i, "method": method, "imports": {}}
        )
        expected = ref[4 * i + method]
        assert data["iter"] == expected["iter"]
        for k in ("errors", "trace", "pairedRMSE"):
            close(data[k], expected[k], atol=1e-7)
