"""Read ASCII vertex records and export XYZ coordinates."""

from pathlib import Path

import numpy as np


def load(path):
    ext = Path(path).suffix.lower()
    lines = iter(Path(path).read_text(encoding="utf-8-sig").splitlines())
    fields = []
    count = None
    if ext == ".ply":
        vertex = False
        for line in lines:
            if line.startswith("element "):
                vertex = line.startswith("element vertex ")
                if vertex:
                    count = int(line.split()[-1])
            if vertex and line.startswith("property "):
                fields.append(line.split()[-1])
            if line.strip() == "end_header":
                break
    elif ext == ".pcd":
        for line in lines:
            if line.upper().startswith("FIELDS "):
                fields = line.lower().split()[1:]
            if line.upper().startswith("DATA "):
                if line.split()[-1].lower() != "ascii":
                    raise ValueError("ASCII only")
                break
    idx = [fields.index(k) for k in "xyz"] if fields else range(3)
    pts = []
    for line in lines:
        tokens = line.replace(",", " ").split()
        if not tokens or tokens[0].startswith("#"):
            continue
        if ext in [".obj", ".stl"]:
            if tokens.pop(0) != ("v" if ext == ".obj" else "vertex"):
                continue
        pts.append([float(tokens[i]) for i in idx])
        if len(pts) == count:
            break
    if len(pts) < 3 or not np.isfinite(pts).all():
        raise ValueError("Need at least three finite points")
    return pts


def save(path, points):
    n = len(points)
    headers = {
        ".ply": f"ply\nformat ascii 1.0\nelement vertex {n}\nproperty double x\nproperty double y\nproperty double z\nend_header",
        ".pcd": f"VERSION .7\nFIELDS x y z\nSIZE 8 8 8\nTYPE F F F\nCOUNT 1 1 1\nWIDTH {n}\nHEIGHT 1\nVIEWPOINT 0 0 0 1 0 0 0\nPOINTS {n}\nDATA ascii",
    }
    np.savetxt(
        path, points, header=headers.get(Path(path).suffix.lower(), ""), comments=""
    )
