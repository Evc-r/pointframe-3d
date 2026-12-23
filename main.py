"""Orthographic 3-D registration viewport."""

import copy

import cloud_io
import numpy as np
import pyqtgraph as pg
from desktop import (
    Lab,
    blue,
    cfg,
    colors,
    fmt,
    gray,
    green,
    ink,
    launch,
    orange,
)
from engine import Session
from PySide6 import QtWidgets as W
from scipy.spatial.transform import Rotation


class Cloud(Lab):
    interval = 90

    def __init__(self):
        super().__init__(
            "Pointframe 3D",
            "Source · blue     Target · orange     |     Drag to orbit · Middle drag to pan · Scroll to zoom",
            1.6,
        )
        self.canvas.setLabel("bottom", "Camera horizontal", "m")
        self.canvas.setLabel("left", "Camera vertical", "m")
        self.imports = {}
        self.angle = np.array([55.0, -28.0])
        self.o.update(
            matches=False,
            normals=False,
            centers=True,
            axes=False,
            before=False,
            split=False,
            paired=False,
            output="Registered",
        )
        self.table.cellClicked.connect(self.select_curve)
        self.field(
            "method",
            "Algorithm",
            choices=[s.replace("Â", "") for s in cfg["names"]],
            change=self.reset,
        )
        self.field(
            "shape",
            "Geometry",
            choices=["Aircraft", "Box", "Ellipsoid", "Torus"],
            change=self.clear,
        )
        for k, l, a, b, s in [
            ("count", "Points", 10, 6000, 10),
            ("overlap", "Overlap %", 1, 100, 1),
            ("outliers", "Outliers %", 0, 100, 1),
            ("noise", "Noise σ", 0, 1, 0.001),
            ("gate", "Gate m", 0.001, 100, 0.01),
            ("max", "Iterations", 1, 500, 1),
            ("tol", "Tolerance", 0.00000001, 0.1, 0.0000001),
        ]:
            self.field(k, l, a, b, s, change=self.reset)
        self.section("View")
        for k, l in [
            ("split", "Before / after"),
            ("before", "Show original"),
            ("matches", "Matches"),
            ("normals", "Surface normals"),
            ("centers", "Centroids"),
            ("axes", "Principal axes"),
        ]:
            self.field(k, l)
        self.button("Fit view", self.fitview)
        self.section("Files · ASCII")
        for name in ["source", "target"]:
            self.button("Import " + name, lambda name=name: self.read(name))
        self.button("Clear imports", self.clear)
        self.field("paired", "Rows correspond", change=self.reset)
        self.field("output", "Export", choices=["Registered", "Original", "Target"])
        self.button("Save cloud", self.save)
        for name, keys in [
            ("Source", ["angles", "offset"]),
            ("Target", ["targetAngles", "targetOffset"]),
        ]:
            self.section(name + " pose")
            for k in keys:
                rot = "angles" in k.lower()
                for i, c in enumerate("XYZ"):
                    self.o[k + c] = self.o[k][i]
                    self.field(
                        k + c,
                        c + (" °" if rot else " m"),
                        -180 if rot else -50,
                        180 if rot else 50,
                        0.5 if rot else 0.01,
                        change=self.reset,
                    )
        self.labels = []
        for name, c in zip("XYZ", [blue, green, orange]):
            label = pg.TextItem(name, color=c)
            self.canvas.addItem(label)
            self.labels.append(label)
        self.reset()

    def read(self, name):
        path = W.QFileDialog.getOpenFileName(
            self, "Import " + name, "", "Cloud (*.ply *.pcd *.xyz *.obj *.stl)"
        )[0]
        if path:
            try:
                self.imports[name] = cloud_io.load(path)
            except (ValueError, IndexError, OSError) as e:
                return W.QMessageBox.warning(self, "Import", str(e))
            self.reset()
            self.fitview()

    def save(self):
        path = W.QFileDialog.getSaveFileName(
            self, "Save", "cloud.xyz", "Cloud (*.xyz *.pcd *.ply)"
        )[0]
        if path:
            cloud_io.save(
                path,
                {
                    "Registered": self.r["current"],
                    "Original": self.scene["P"],
                    "Target": self.scene["Q"],
                }[self.o["output"]],
            )

    def clear(self):
        self.imports = {}
        self.reset()

    def fitview(self):
        self.canvas.autoRange()

    def reset(self):
        self.stop()
        for k in ["angles", "targetAngles", "offset", "targetOffset"]:
            self.o[k] = [self.o[k + c] for c in "XYZ"]
        self.r = self.session.handle(
            dict(
                action="reset",
                o=self.o.copy(),
                imports=self.imports,
                paired=self.o["paired"],
            )
        )
        self.scene = self.r["scene"]
        self.render()

    def tick(self):
        self.r = self.session.handle(dict(action="step"))
        if self.r["status"]:
            self.stop()
        self.render()

    def pointer(self, p, start):
        if not start:
            self.angle += (
                np.array([1, -1])
                * (p - self.last)[::-1]
                * 180
                / max(0.001, np.ptp(self.canvas.viewRange()[0]))
            )
        self.last = p
        self.render()

    def refresh(self):
        self.render()
        if self.o["split"]:
            self.fitview()

    def render(self):
        self.begin()
        r, s, o = self.r, self.scene, self.o
        M = Rotation.from_euler("zx", self.angle[::-1], degrees=True).as_matrix()[:2].T
        d = (
            np.array([np.ptp(np.vstack([s["P"], s["Q"]]) @ M, axis=0)[0] * 0.65, 0])
            if o["split"]
            else np.zeros(2)
        )

        def segments(key, a, b, color):
            self.draw(key, np.stack([a, b, np.full_like(a, np.nan)], axis=1), color, 1)

        if o["matches"] and r["pairs"]:
            segments(
                "pairs",
                np.array([x["p"] for x in r["pairs"]]) @ M + d,
                np.array([x["q"] for x in r["pairs"]]) @ M + d,
                gray,
            )
        if o["normals"]:
            segments(
                "normal",
                s["Q"][::12] @ M + d,
                (s["Q"][::12] + 0.09 * s["normals"][::12]) @ M + d,
                green,
            )
        if o["split"]:
            self.draw("oldtarget", s["Q"] @ M - d, orange, 0, 3)
        if o["before"] or o["split"]:
            self.draw("old", s["P"] @ M - d, gray if not o["split"] else blue, 0, 3)
        self.draw("target", s["Q"] @ M + d, orange, 0, 4)
        self.draw("source", r["current"] @ M + d, blue, 0, 3)
        for i, a in enumerate([s["target"], r["axes"]]):
            center = a["center"] @ M + d
            if o["centers"]:
                self.draw(i, [center], ink, 0, 13, "+")
            if o["axes"]:
                segments(
                    "axes" + str(i),
                    np.tile(center, (3, 1)),
                    center
                    + (a["vectors"] * np.sqrt(np.maximum(0, a["values"]))[:, None]) @ M,
                    ink,
                )
        for i, c in enumerate([blue, green, orange]):
            self.draw("axis" + str(i), [[0, 0], M[i] * 0.45], c, 2)
            self.labels[i].setPos(*(M[i] * 0.49))
        self.status.setText(
            f"{r['status'] or 'Iteration ' + str(r['iter'])}    •    RMSE {fmt(r['trace'][-1])} m    •    {r['count']} matches    •    det R {r['det']:.4f}"
        )
        self.inspect(
            {
                "Rigid fit": "a,b are matched means. H = UΣVᵀ couples centered coordinates. R = V diag(1,1,±1) Uᵀ excludes reflections. t = b − Ra. Plane ICP fits projections on normals instead.",
                "Fit": r["last"] or r["proposed"],
                "Target": s["target"],
                **{
                    k: r[k]
                    for k in [
                        "axes",
                        "homogeneous",
                        "errors",
                        "pairedRMSE",
                        "planeRank",
                    ]
                },
            }
        )
        self.chart("RMSE (m) by iteration", [(r["trace"], blue)])

    def select_curve(self, row, column):
        if hasattr(self, "curves"):
            index = row // 4 * 4
            self.chart(
                self.rows[row + 1][0] + " · RMSE by iteration",
                self.curves[index : index + 4],
            )

    def experiment(self):
        o, imports = copy.deepcopy((self.o, self.imports))

        def run():
            session = Session()
            rows = []
            lines = []
            for i, name in enumerate(
                ["Current", "Noise", "Outliers", "Overlap", "Rotation"]
            ):
                for j, method in enumerate(cfg["names"]):
                    r = session.handle(
                        dict(action="trial", o=o, imports=imports, i=i, method=j)
                    )
                    rows.append(
                        [
                            name,
                            method.replace("Â", ""),
                            r["trace"][-1],
                            r["pairedRMSE"],
                            *r["errors"],
                            r["iter"],
                            r["ms"],
                            r["status"],
                        ]
                    )
                    lines.append((r["trace"], colors[j]))
            self.curves = lines
            return (
                [
                    "Case",
                    "Method",
                    "RMSE",
                    "Paired",
                    "Angle °",
                    "Shift",
                    "Steps",
                    "ms",
                    "State",
                ],
                rows,
                lines[:4],
            )

        return run


if __name__ == "__main__":
    launch(Cloud)
