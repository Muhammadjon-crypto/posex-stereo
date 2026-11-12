"""Figure 2: PoseMend repairing a real inverted stereocentre (7POQ / 7WK, Uni-Mol self-docking).

Every coordinate, volume and displacement is read or computed from the actual pose
files; nothing in the drawing is placed by hand. Run from a directory holding:

  raw.sdf              Uni-Mol prediction   (chirality check: FAIL, S)
                       <- unimol_seed42_poses.zip :: 7POQ_7WK.sdf
  repaired_v2.sdf      PoseMend output      (PASS, R)
                       <- data/poses/poses_repaired_v2.zip :: poses_repaired_v2/7POQ_7WK.sdf
  7POQ_7WK_ligand.sdf  crystal reference    (R)
                       <- posex_set.zip :: posex_self_docking_set/7POQ_7WK/7POQ_7WK_ligand.sdf

Requires rdkit and matplotlib. Writes fig_repair_example.{pdf,png}.

Panels (a) and (b) are drawn as the standard CIP construction: the molecule is rotated
so the implicit hydrogen points directly away from the viewer, then the three heavy
substituents are projected onto the screen plane and the 1 -> 2 -> 3 priority arc is
drawn in whichever sense the real coordinates give. The sense is asserted against
RDKit's own R/S assignment, so a drawing error cannot pass silently.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Arc
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Nimbus Roman", "Times New Roman", "DejaVu Serif"],
    "font.size": 8,
    "pdf.fonttype": 42,
})

CART = "#C0392B"   # before / wrong hand
TORS = "#1E8449"   # after / correct hand
GREY = "#8A857C"
BLUE = "#1F6FEB"
ATOMCOL = {"C": "#3C3C3C", "O": "#B03A2E", "N": "#2471A3"}

CENTRE = 2


def load(p):
    m = Chem.MolFromMolFile(p, removeHs=True, sanitize=True)
    Chem.AssignStereochemistryFrom3D(m)
    rdCIPLabeler.AssignCIPLabels(m)
    return m


raw, rep, xtal = load("raw.sdf"), load("repaired_v2.sdf"), load("7POQ_7WK_ligand.sdf")
X = raw.GetConformer().GetPositions()
Y = rep.GetConformer().GetPositions()

nbrs = [a.GetIdx() for a in raw.GetAtomWithIdx(CENTRE).GetNeighbors()]
# CIP priority: highest first (the implicit H is always lowest, so it faces away)
rank = {i: int(raw.GetAtomWithIdx(i).GetProp("_CIPRank")) for i in nbrs}
prio = sorted(nbrs, key=lambda i: -rank[i])

LABEL = {m: m.GetAtomWithIdx(CENTRE).GetPropsAsDict().get("_CIPCode", "?")
         for m in (raw, rep, xtal)}


def chiral_volume(P):
    a, b, c = (P[i] - P[CENTRE] for i in nbrs)
    return float(np.dot(a, np.cross(b, c)))


V_raw, V_rep = chiral_volume(X), chiral_volume(Y)
disp = np.linalg.norm(X - Y, axis=1)


def project(P):
    """Rotate so the implicit H points away from the viewer; return screen coords."""
    c = P[CENTRE]
    dirs = [(P[i] - c) / np.linalg.norm(P[i] - c) for i in nbrs]
    h = -sum(dirs)
    z = h / np.linalg.norm(h)                 # viewing direction (H goes into the page)
    u = np.array([1.0, 0.0, 0.0])
    u = u - z * np.dot(u, z)
    if np.linalg.norm(u) < 1e-6:
        u = np.array([0.0, 1.0, 0.0]) - z * np.dot(np.array([0.0, 1.0, 0.0]), z)
    u /= np.linalg.norm(u)
    v = np.cross(u, z)                        # screen-up for a camera looking along +z
    pts = {i: np.array([np.dot(P[i] - c, u), np.dot(P[i] - c, v)]) for i in nbrs}
    # rotate in-plane so the highest-priority substituent sits at 12 o'clock
    a0 = np.arctan2(*pts[prio[0]][::-1])
    th = np.pi / 2 - a0
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    return {i: R @ p for i, p in pts.items()}


def turn_sense(pts):
    """+1 if 1->2->3 runs counter-clockwise on screen, -1 if clockwise."""
    p1, p2, p3 = (pts[i] for i in prio)
    a, b = p2 - p1, p3 - p2
    return float(np.sign(a[0] * b[1] - a[1] * b[0]))


# --- self-check: geometry must agree with RDKit's own CIP label ------------
for mol, P in ((raw, X), (rep, Y)):
    s = turn_sense(project(P))
    expected = "S" if s > 0 else "R"      # clockwise (negative) = R
    assert expected == LABEL[mol], (expected, LABEL[mol])
print("geometry/CIP self-check passed:", {"raw": LABEL[raw], "repaired": LABEL[rep],
                                          "crystal": LABEL[xtal]})


def draw_centre(ax, P, colour, title, sublines):
    pts = project(P)
    lim = 1.0
    for n, i in enumerate(prio):
        p = pts[i] / np.linalg.norm(pts[i]) * 0.74
        sym = raw.GetAtomWithIdx(i).GetSymbol()
        ax.plot([0, p[0]], [0, p[1]], color=colour, lw=1.9,
                solid_capstyle="round", zorder=2)
        ax.scatter(*p, s=215, color=ATOMCOL.get(sym, "#3C3C3C"),
                   edgecolor="white", linewidth=1.0, zorder=4)
        ax.text(p[0], p[1], f"{sym}{i}", color="white", fontsize=6.2,
                ha="center", va="center", zorder=5, fontweight="bold")
        off = p / np.linalg.norm(p) * 0.26
        ax.text(p[0] + off[0], p[1] + off[1], f"({n + 1})", color="#6B6B6B",
                fontsize=6.2, ha="center", va="center", zorder=5)
    # the stereocentre, with the hydrogen pointing into the page
    ax.scatter(0, 0, s=215, color=colour, edgecolor="white", linewidth=1.1, zorder=4)
    ax.text(0, 0, "C2", color="white", fontsize=6.4, ha="center", va="center",
            zorder=5, fontweight="bold")
    ax.scatter(0, 0, s=520, facecolor="none", edgecolor=colour, linewidth=0.7,
               linestyle=(0, (2, 2)), zorder=1)
    ax.text(0, -0.70, "H points away", color="#6B6B6B", fontsize=6.2,
            ha="center", va="center", zorder=6,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.9))

    # priority arrows 1 -> 2 -> 3, curved in the sense the real coordinates give
    s = turn_sense(pts)
    unit = {i: pts[i] / np.linalg.norm(pts[i]) * 0.74 for i in nbrs}
    for a, b in ((prio[0], prio[1]), (prio[1], prio[2])):
        ax.add_patch(FancyArrowPatch(
            unit[a], unit[b], arrowstyle="-|>", mutation_scale=8,
            connectionstyle=f"arc3,rad={0.30 * s:+.2f}",
            color=colour, lw=1.15, alpha=0.85, zorder=3,
            shrinkA=11, shrinkB=11))
    ax.text(0, -1.02, "counter-clockwise" if s > 0 else "clockwise",
            color=colour, fontsize=6.8, ha="center", style="italic")

    ax.set_xlim(-lim - 0.18, lim + 0.18)
    ax.set_ylim(-lim - 0.42, lim + 0.18)
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_title(title, fontsize=8.5, pad=1)
    for k, (txt, col) in enumerate(sublines):
        ax.text(0.5, -0.055 - 0.085 * k, txt, transform=ax.transAxes, ha="center",
                va="top", color=col, fontsize=7.6 if k == 0 else 7.2,
                style="normal" if k == 0 else "italic")


fig = plt.figure(figsize=(7.1, 2.75))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.35], wspace=0.10,
                      left=0.015, right=0.985, top=0.92, bottom=0.22)

ax1 = fig.add_subplot(gs[0, 0])
draw_centre(ax1, X, CART, "(a)  Uni-Mol prediction",
            [(f"$V = {V_raw:+.2f}$ $\\mathrm{{\\AA}}^3$,  assigned $S$", CART),
             ("chirality check: fail", CART)])

ax2 = fig.add_subplot(gs[0, 1])
draw_centre(ax2, Y, TORS, "(b)  after PoseMend",
            [(f"$V = {V_rep:+.2f}$ $\\mathrm{{\\AA}}^3$,  assigned $R$", TORS),
             ("chirality check: pass; crystal is $R$", TORS)])

# (c) per-atom displacement
ax3 = fig.add_subplot(gs[0, 2])
order = np.argsort(-disp)
labels = [f"{raw.GetAtomWithIdx(int(i)).GetSymbol()}{int(i)}" for i in order]
arom = [raw.GetAtomWithIdx(int(i)).GetIsAromatic() for i in order]
cols = [BLUE if a else GREY for a in arom]
cols[0] = TORS
ypos = np.arange(len(order))
ax3.barh(ypos, disp[order], color=cols, height=0.74, linewidth=0)
ax3.set_yticks(ypos[:8])
ax3.set_yticklabels(labels[:8], fontsize=6.2)
ax3.invert_yaxis()
ax3.set_xlabel("displacement from the predicted pose ($\\mathrm{\\AA}$)", fontsize=7.5)
ax3.set_title("(c)  what the repair moved", fontsize=8.5, pad=4)
ax3.tick_params(axis="x", labelsize=6.5)
ax3.spines[["top", "right"]].set_visible(False)
ax3.grid(axis="x", color="#DDDDDD", lw=0.5)
ax3.set_axisbelow(True)
ax3.set_ylim(len(order) - 0.3, -0.7)
ax3.text(0.97, 0.07,
         f"max {disp.max():.2f} $\\mathrm{{\\AA}}$ (C{CENTRE}, green)\n"
         f"{int((disp > 0.1).sum())} of {len(disp)} heavy atoms move $>0.1$ "
         f"$\\mathrm{{\\AA}}$\n"
         f"aromatic ring (blue) $\\leq$ "
         f"{max(d for d, a in zip(disp[order], arom) if a):.2f} $\\mathrm{{\\AA}}$",
         transform=ax3.transAxes, ha="right", va="bottom", fontsize=6.6,
         color="#3C3C3C")

fig.savefig("fig_repair_example.pdf", bbox_inches="tight")
fig.savefig("fig_repair_example.png", dpi=220, bbox_inches="tight")
print(f"V_raw={V_raw:+.3f} V_rep={V_rep:+.3f} max_disp={disp.max():.3f} "
      f"n_moved={(disp > 0.1).sum()}/{len(disp)} prio={prio}")
