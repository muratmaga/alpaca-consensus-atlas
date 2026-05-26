"""rebind_apes_views.py — Re-apply view bindings for apes display models.

Slicer can leave stale view singletons hanging around after a layout switch
or SH folder visibility toggle, and the displayNode-to-view binding then
points at a node whose 3-D widget doesn't exist any more. This script walks
the CURRENT 3-D widgets in the active layout, reads each widget's view node
tag (e.g. ``apes_mix_v_1_2``), looks up the model that belongs in that cell
by name, and rebinds it to the live view.

Use any time the display goes wrong:

    exec(open("/home/maga/Desktop/gpa-experiments/Final_Set/scripts/visualization/rebind_apes_views.py").read())

It also flips ``visibility`` back on (in case SH visibility was toggled off
while the binding was being lost) and forces a re-render. Idempotent;
no-op on non-apes models.
"""
import re
import slicer

SPECIES_ORDER = ["Gorilla", "Pan_troglodytes", "Pongo_pygmaeus"]

_TAG_PAT = re.compile(r"^apes_(full|mix|fem)_v_(\d+)_(\d+)$")


def cell_to_model_name(ds, r, c):
    """Given (dataset, row, col), return the expected model name (or None
    for intentionally-empty FEM cols 2/3)."""
    if r < 0 or r >= len(SPECIES_ORDER):
        return None
    species = SPECIES_ORDER[r]
    if ds == "fem":
        # cols 0 = F raw, 1 = F atlas, 2 & 3 are blank
        if c == 0: return f"fem_{species}_Female_raw"
        if c == 1: return f"fem_{species}_Female_atlas"
        return None
    # full / mix: cols 0 M raw, 1 M atlas, 2 F raw, 3 F atlas
    if c == 0: return f"{ds}_{species}_Male_raw"
    if c == 1: return f"{ds}_{species}_Male_atlas"
    if c == 2: return f"{ds}_{species}_Female_raw"
    if c == 3: return f"{ds}_{species}_Female_atlas"
    return None


def _model_by_name(name):
    """Walk model nodes in scene order; return the first whose name matches."""
    for node in slicer.util.getNodesByClass("vtkMRMLModelNode"):
        if node.GetName() == name:
            return node
    return None


def rebind_apes_views(verbose=True):
    """For every CURRENTLY-VISIBLE 3-D widget whose view node is an apes
    cell, rebind the corresponding model node, force visibility on, and
    force a re-render. Stale (hidden) widgets from other layouts are
    skipped so we never bind a model to a view that has no on-screen
    presence."""
    lm = slicer.app.layoutManager()
    bound = 0
    skipped_invisible = 0
    no_model = []
    bound_log = []
    for i in range(lm.threeDViewCount):
        w = lm.threeDWidget(i)
        if w is None:
            continue
        if not w.isVisible():
            skipped_invisible += 1
            continue
        vn = w.mrmlViewNode()
        if vn is None:
            continue
        tag = vn.GetSingletonTag() or ""
        m = _TAG_PAT.match(tag)
        if not m:
            continue
        ds, r, c = m.group(1), int(m.group(2)), int(m.group(3))
        expected = cell_to_model_name(ds, r, c)
        if expected is None:
            continue  # FEM empty col
        model = _model_by_name(expected)
        if model is None:
            no_model.append((expected, tag))
            continue
        dn = model.GetDisplayNode()
        if dn is None:
            continue
        # Aggressive rebind: clear then add, force visibility, mark dirty,
        # re-render. This sequence pushes through Slicer's caching.
        dn.RemoveAllViewNodeIDs()
        dn.AddViewNodeID(vn.GetID())
        dn.SetVisibility(True)
        dn.SetOpacity(1.0)
        dn.Modified()
        model.Modified()
        if w.threeDView() is not None:
            w.threeDView().forceRender()
        bound += 1
        bound_log.append((expected, tag))
    # Final UI pass to let Slicer process the binding/render events.
    slicer.app.processEvents()
    if verbose:
        print(f"[rebind_apes_views] re-bound {bound} model(s) to visible widgets "
              f"(skipped {skipped_invisible} hidden widget(s) from inactive layouts)")
        for name, tag in bound_log:
            print(f"    {name}  →  {tag}")
        if no_model:
            print(f"  no model named for {len(no_model)} cell(s) "
                  "(not loaded — re-run the corresponding display script):")
            for name, tag in no_model[:6]:
                print(f"    expected '{name}' for view {tag}")
            if len(no_model) > 6:
                print(f"    ... and {len(no_model)-6} more")


rebind_apes_views()
