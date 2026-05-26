"""apes_camera_state.py — capture and replay 3-D camera state across scene resets.

Two helpers:

    save_camera(path)      — writes the camera state of the first 3-D view
                              (top-left cell) to a JSON file.
    apply_camera(path)     — reads that JSON and applies it to every
                              currently-visible 3-D view, so all cells share
                              the same zoom / focal point / orientation.

Default path is apes_camera.json next to this script — persists across
scene resets so you can capture from Full's first view, reset the scene,
load MIX, and apply the same camera to MIX's cells.

Typical workflow:
    # In Full layout, after adjusting the top-left viewport to taste:
    exec(open("/home/maga/Desktop/gpa-experiments/Final_Set/scripts/visualization/apes_camera_state.py").read())
    save_camera()
    apply_camera()      # spreads view 0's state to all 12 cells in Full
    # take Full screenshot...

    # Reset scene; load MIX script; then:
    exec(open(".../apes_camera_state.py").read())
    apply_camera()      # all MIX cells get the same camera
    # take MIX screenshot... and so on for FEM.

This script DEFINES the helpers AND auto-runs neither — call save_camera()
or apply_camera() explicitly so you decide when to capture / apply.
"""
import json
import os
import slicer

DEFAULT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "apes_camera.json")


def _camera_of_view(view_widget):
    """Return the vtkCamera object backing this widget's 3-D view."""
    if view_widget is None or view_widget.threeDView() is None:
        return None
    rw = view_widget.threeDView().renderWindow()
    if rw is None:
        return None
    renderer = rw.GetRenderers().GetFirstRenderer()
    if renderer is None:
        return None
    return renderer.GetActiveCamera()


def _first_visible_view():
    """Return the first visible 3-D widget (the top-left cell of the active
    layout), or None if no visible view exists."""
    lm = slicer.app.layoutManager()
    for i in range(lm.threeDViewCount):
        w = lm.threeDWidget(i)
        if w is not None and w.isVisible():
            return w
    return None


def save_camera(path=DEFAULT_PATH):
    """Capture position / focal / view-up / parallel scale / etc. from the
    first visible 3-D view and write to `path`."""
    w = _first_visible_view()
    cam = _camera_of_view(w)
    if cam is None:
        print(f"[save_camera] no visible 3-D view to capture")
        return None
    state = {
        "position":         list(cam.GetPosition()),
        "focal_point":      list(cam.GetFocalPoint()),
        "view_up":          list(cam.GetViewUp()),
        "parallel":         bool(cam.GetParallelProjection()),
        "parallel_scale":   cam.GetParallelScale(),
        "view_angle":       cam.GetViewAngle(),
        "clipping_range":   list(cam.GetClippingRange()),
    }
    with open(path, "w") as f:
        json.dump(state, f, indent=2)
    print(f"[save_camera] captured from view in {w.mrmlViewNode().GetSingletonTag() or '?'}"
          f"  →  {path}")
    return state


def apply_camera(path=DEFAULT_PATH):
    """Apply the camera state in `path` to every visible 3-D view."""
    if not os.path.isfile(path):
        print(f"[apply_camera] file not found: {path}  (call save_camera() first)")
        return 0
    with open(path) as f:
        state = json.load(f)
    lm = slicer.app.layoutManager()
    applied = 0
    for i in range(lm.threeDViewCount):
        w = lm.threeDWidget(i)
        if w is None or not w.isVisible():
            continue
        cam = _camera_of_view(w)
        if cam is None:
            continue
        cam.SetPosition(*state["position"])
        cam.SetFocalPoint(*state["focal_point"])
        cam.SetViewUp(*state["view_up"])
        if state.get("parallel"):
            cam.ParallelProjectionOn()
        else:
            cam.ParallelProjectionOff()
        cam.SetParallelScale(state["parallel_scale"])
        cam.SetViewAngle(state["view_angle"])
        cr = state.get("clipping_range")
        if cr and len(cr) == 2:
            cam.SetClippingRange(*cr)
        w.threeDView().forceRender()
        applied += 1
    slicer.app.processEvents()
    print(f"[apply_camera] applied {path}  →  {applied} visible view(s)")
    return applied


print("[apes_camera_state] helpers ready:")
print("    save_camera([path])   — capture top-left viewport's camera to JSON")
print("    apply_camera([path])  — apply that JSON to every visible viewport")
print(f"    default path: {DEFAULT_PATH}")
