"""run_apes_pipeline.py — one-shot Slicer driver.

Runs the alignment preprocessor, then each display script, capturing a PNG
of the layout viewport after each. Exits Slicer when finished.

Invocation:
    ~/Downloads/Slicer/Slicer --no-splash --python-script \
        scripts/visualization/run_apes_pipeline.py
"""
import os
import sys
import time
import traceback

import slicer
import qt

VIS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO    = os.path.abspath(os.path.join(VIS_DIR, "..", ".."))
OUT_DIR = os.path.join(REPO, "AtlasImages")
LOG     = "/tmp/apes_pipeline.log"

os.makedirs(OUT_DIR, exist_ok=True)
log_fh = open(LOG, "w", buffering=1)


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    log_fh.write(line + "\n")


def run_script(path):
    log(f"========== running {os.path.basename(path)} ==========")
    with open(path) as fh:
        code = fh.read()
    exec(compile(code, path, "exec"), {"__name__": "__main__"})


def wait_render(seconds=3):
    """Force-render all 3-D views and process Qt events for `seconds`."""
    lm = slicer.app.layoutManager()
    for i in range(lm.threeDViewCount):
        w = lm.threeDWidget(i)
        if w and w.threeDView():
            w.threeDView().forceRender()
    deadline = time.time() + seconds
    while time.time() < deadline:
        slicer.app.processEvents()
        qt.QThread.msleep(50)


def capture_layout(out_path):
    """Grab the layout viewport (all 3-D cells) into a PNG."""
    lm = slicer.app.layoutManager()
    viewport = lm.viewport()
    if viewport is None:
        log(f"  ERROR: layoutManager().viewport() is None")
        return
    try:
        pixmap = viewport.grab()
    except Exception:
        pixmap = qt.QPixmap.grabWidget(viewport)
    pixmap.save(out_path)
    log(f"  saved {out_path}")


try:
    log("=" * 60)
    log("Apes visualisation pipeline starting")
    log("=" * 60)

    # Step 1: alignment preprocessor (uses /tmp/USNM252580-ALIGNED.ply)
    run_script(os.path.join(VIS_DIR, "align_apes_specimens.py"))

    # Step 2-4: each display script + screenshot capture
    for dataset, script in [
        ("full", "display_apes_specimens.py"),
        ("mix",  "display_apes_specimens_mix.py"),
        ("fem",  "display_apes_specimens_fem.py"),
    ]:
        run_script(os.path.join(VIS_DIR, script))
        wait_render(seconds=4)
        capture_layout(os.path.join(OUT_DIR, f"apes_{dataset}_layout.png"))

    log("=" * 60)
    log(f"All done. Captures in {OUT_DIR}/")

except Exception as exc:
    log(f"FATAL: {exc}")
    traceback.print_exc(file=log_fh)
    traceback.print_exc()

finally:
    log_fh.close()
    # Exit Slicer cleanly
    qt.QTimer.singleShot(500, lambda: slicer.util.exit(0))
