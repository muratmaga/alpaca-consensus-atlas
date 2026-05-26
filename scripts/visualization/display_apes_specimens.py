"""display_apes_specimens.py — Slicer-only visualisation script (Full 81).

Loads pre-aligned PLYs from models/apes/apes_aligned/ (produced by
align_apes_specimens.py) and arranges them in a 3 × 4 custom layout
(Gorilla / Pan / Pongo × Male raw, Male atlas, Female raw, Female atlas).

Run inside Slicer's Python console:
    exec(open("/home/maga/Desktop/gpa-experiments/Final_Set/scripts/visualization/display_apes_specimens.py").read())

If a needed aligned PLY is missing the script prints which one and exits;
re-run align_apes_specimens.py (which holds the OVERRIDES) and try again.
"""
import os, json
import slicer


DATASET    = "full"
CACHE_DIR  = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "models", "apes", "apes_aligned"))
MANIFEST   = os.path.join(CACHE_DIR, f"{DATASET}_manifest.json")

SPECIES_ORDER = ["Gorilla", "Pan_troglodytes", "Pongo_pygmaeus"]
SPECIES_LABEL = {"Gorilla": "Gorilla", "Pan_troglodytes": "Pan", "Pongo_pygmaeus": "Pongo"}
SEXES = ["Male", "Female"] if DATASET != "fem" else ["Female"]


# ── Load manifest ──────────────────────────────────────────────────────────
if not os.path.isfile(MANIFEST):
    raise RuntimeError(f"Manifest not found: {MANIFEST}\n"
                       "Run align_apes_specimens.py first.")
with open(MANIFEST) as f:
    manifest = json.load(f)
picks = manifest["picks"]   # "<species>|<sex>" → {usnm, exp_id, raw, atlas}


# ── Build custom layout ─────────────────────────────────────────────────────
N_COLS = len(SEXES) * 2
N_ROWS = len(SPECIES_ORDER)

def col_to_sex_kind(c):
    return SEXES[c // 2], ["raw", "atlas"][c % 2]

def cell_label(species, sex, kind):
    """Short titlebar label — USNM goes inside the viewport via cornerAnnotation."""
    return f"{SPECIES_LABEL[species]} | {sex[0]} {kind}"

def tag_for(r, c):
    return f"apes_{DATASET}_v_{r}_{c}"

xml_lines = ['<layout type="vertical">']
for r, species in enumerate(SPECIES_ORDER):
    xml_lines.append('  <item><layout type="horizontal">')
    for c in range(N_COLS):
        sex, kind = col_to_sex_kind(c)
        tag  = tag_for(r, c)
        label = cell_label(species, sex, kind)
        xml_lines.append(
            f'    <item><view class="vtkMRMLViewNode" singletontag="{tag}">'
            f'<property name="viewlabel" action="default">{label}</property>'
            f'</view></item>'
        )
    xml_lines.append('  </layout></item>')
xml_lines.append('</layout>')
layout_xml = "\n".join(xml_lines)

LAYOUT_ID = {"full": 11001, "mix": 11002, "fem": 11003}[DATASET]
ln = slicer.app.layoutManager().layoutLogic().GetLayoutNode()
if ln.IsLayoutDescription(LAYOUT_ID):
    ln.SetLayoutDescription(LAYOUT_ID, layout_xml)
else:
    ln.AddLayoutDescription(LAYOUT_ID, layout_xml)
slicer.app.layoutManager().setLayout(LAYOUT_ID)


# ── Helpers ─────────────────────────────────────────────────────────────────
def view_by_tag(tag):
    for node in slicer.util.getNodesByClass("vtkMRMLViewNode"):
        if node.GetSingletonTag() == tag:
            return node
    return None

def widget_for_view(view_node):
    lm = slicer.app.layoutManager()
    for i in range(lm.threeDViewCount):
        w = lm.threeDWidget(i)
        if w and w.mrmlViewNode() is view_node:
            return w
    return None

def set_corner_text(view_node, text):
    """Show `text` in the upper-left corner of the given 3-D view."""
    w = widget_for_view(view_node)
    if w is None or w.threeDView() is None:
        return
    ann = w.threeDView().cornerAnnotation()
    # corner index: 0=lower-left, 1=lower-right, 2=upper-left, 3=upper-right
    ann.SetText(2, text)
    tp = ann.GetTextProperty()
    tp.SetFontSize(20)
    tp.SetBold(True)
    tp.SetColor(1.0, 1.0, 0.4)
    ann.Modified()

ATTR_KEY = f"apes_display_{DATASET}"
# Remove model nodes previously loaded by this script
for existing in list(slicer.util.getNodesByClass("vtkMRMLModelNode")):
    if existing.GetAttribute(ATTR_KEY) == "1":
        slicer.mrmlScene.RemoveNode(existing)


# ── Load aligned PLYs into their cells ─────────────────────────────────────
loaded = 0
for r, species in enumerate(SPECIES_ORDER):
    for c in range(N_COLS):
        sex, kind = col_to_sex_kind(c)
        pick = picks.get(f"{species}|{sex}")
        if pick is None:
            print(f"  [{r},{c}] no pick for {species}|{sex}")
            continue
        fname = pick.get(kind)
        if not fname:
            print(f"  [{r},{c}] missing {kind} entry in manifest for {species}|{sex}")
            continue
        path = os.path.join(CACHE_DIR, fname)
        if not os.path.isfile(path):
            print(f"  [{r},{c}] missing aligned file: {path}  "
                  "(re-run align_apes_specimens.py)")
            continue
        model = slicer.util.loadModel(path)
        model.SetAttribute(ATTR_KEY, "1")
        # Display in only this cell's view
        view = view_by_tag(tag_for(r, c))
        if view is not None:
            dn = model.GetDisplayNode()
            if dn is not None:
                dn.SetViewNodeIDs([view.GetID()])
            # USNM identifier as in-viewport corner overlay
            set_corner_text(view, pick.get("usnm", "").replace(".ply", ""))
        loaded += 1


# ── Reset cameras ───────────────────────────────────────────────────────────
lm = slicer.app.layoutManager()
for i in range(lm.threeDViewCount):
    w = lm.threeDWidget(i)
    if w and w.threeDView():
        w.threeDView().resetFocalPoint()
        w.threeDView().resetCamera()

print(f"[{DATASET}] done — layout {LAYOUT_ID}, {N_ROWS}×{N_COLS} cells, {loaded} models loaded")
