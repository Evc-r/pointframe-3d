import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from main import Cloud
from PySide6.QtWidgets import QApplication


def test_desktop():
    app = QApplication.instance() or QApplication([])
    w = Cloud()
    w.show()
    app.processEvents()
    w.toggle()
    assert w.timer.isActive()
    w.stop()
    w.pointer(np.array([0.4, 0.6]), True)
    w.pointer(np.array([0.45, 0.7]), False)
    w.tick()
    w.tabs.setCurrentIndex(1)
    w.tabs.setCurrentIndex(0)
    assert w.math.toPlainText()
    w.reset()
    for key, control in w.controls.items():
        if hasattr(control, "setCurrentIndex"):
            for i in range(control.count()):
                control.setCurrentIndex(i)
        elif hasattr(control, "setChecked"):
            control.toggle()
            control.toggle()
    w.tick()
    app.processEvents()
    w.close()


def test_cloud_formats(tmp_path):
    import cloud_io

    points = np.eye(3)
    for suffix in ["ply", "pcd", "xyz"]:
        path = tmp_path / ("cloud." + suffix)
        cloud_io.save(path, points)
        np.testing.assert_allclose(cloud_io.load(path), points)
    for suffix, prefix in [("obj", "v"), ("stl", "vertex")]:
        path = tmp_path / ("shape." + suffix)
        path.write_text(
            "".join(prefix + " " + " ".join(map(str, p)) + "\n" for p in points)
        )
        np.testing.assert_allclose(cloud_io.load(path), points)
