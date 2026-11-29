"""Schematic figure (study design): (a) output of one sequence under the restriction conditions and assignment rules,
(b) site register over time, (c) the two ways of choosing sequences for review.
Invented example, no data are read. Usage: python figures/make_fig_design.py (written to figures/out/)
Drawn with ordinary axes in black and grey, with one accent colour for unregistered sequences."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})
MM = 1 / 25.4
INK, GREY, LIGHT, ACC = "#000000", "#6e6e6e", "#e9e9e9", "#c8441b"
W, H = 174.0, 84.0
fig = plt.figure(figsize=(W * MM, H * MM))


def axes(x, y, w, h):
    """Axes from millimetres measured from the lower left corner of the figure."""
    return fig.add_axes([x / W, y / H, w / W, h / H])


def bare(ax, keep=("left", "bottom")):
    for sp in ("left", "bottom", "top", "right"):
        ax.spines[sp].set_visible(sp in keep)
    ax.tick_params(colors=INK, labelsize=6.5)


def letter(x, y, s):
    fig.text(x / W, y / H, s, weight="bold", size=9, va="top", ha="left")


KNOWN = dict(marker="o", ms=4.6, mfc=INK, mec=INK, mew=0.6, ls="none")
UNREG = dict(marker="o", ms=4.6, mfc="white", mec=ACC, mew=1.3, ls="none")
SETUP = dict(marker="o", ms=3.4, mfc=GREY, mec=GREY, mew=0.5, ls="none")
RING = dict(marker="s", ms=9.0, mfc="none", mec=INK, mew=0.7, ls="none")

# ---------------- panel a: output of one sequence ----------------
letter(1, H - 1, "a")
ax = axes(33, 47, 62, 25)
RANKS = ["Other species", "Order", "Family", "Species"]  # y = 0..3
COND = ["None", "Geofence", "Site register,\ncandidate\nmaximum", "Site register,\nancestor\nmapping"]
OUTP = [(3, "raccoon", "correct species", False), (2, "Procyonidae", "correct family", False),
        (0, "wild boar", "reassignment", True), (1, "Carnivora", "correct order", False)]
for y in (1, 2, 3):
    ax.axhline(y, color=LIGHT, lw=0.5, zorder=0)
ax.axhline(0.5, color=INK, lw=0.5, zorder=0)
ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
for i, (y, out, cat, wrong) in enumerate(OUTP):
    ax.plot([i, i], [3, y], color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=1)
    ax.plot([i], [3], marker="o", ms=3.0, mfc="white", mec=GREY, mew=0.6, zorder=2)
    ax.plot([i], [y], zorder=3, **(UNREG if wrong else KNOWN))
    ax.annotate(out, (i, y), xytext=(5, 0), textcoords="offset points", va="center", ha="left", size=6.5,
                color=ACC if wrong else INK)
    ax.text(i, -0.72, cat, ha="center", va="top", size=6.3, color=ACC if wrong else GREY, style="italic")
ax.set_xlim(-0.35, 3.75); ax.set_ylim(-0.45, 3.45)
ax.set_yticks(range(4)); ax.set_yticklabels(RANKS)
ax.set_xticks(range(4)); ax.set_xticklabels(COND, linespacing=1.0)
ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0, pad=2); ax.tick_params(axis="y", length=0, pad=3)
bare(ax, keep=())
ax.text(-0.36, 1.02, "True lineage", transform=ax.transAxes, size=6.3, color=GREY, ha="left", va="bottom", style="italic")
fig.text(6 / W, (H - 1.4) / H, "Sequence of a raccoon in Luxembourg (species not allowed by the geofence).",
         size=6.5, va="top", ha="left")
fig.text(6 / W, (H - 4.4) / H, "Site register: red fox, wild boar, roe deer.", size=6.5, va="top", ha="left")

# ---------------- panel b: site register over time ----------------
letter(101, H - 1, "b")
ax = axes(113, 47, 58, 32)
ev = [(3, "s", 0), (9, "s", 1), (18, "k", 2), (25, "u", 2), (33, "k", 3), (41, "k", 3), (52, "u", 3), (60, "k", 4)]
ax.axvspan(0, 14, color=LIGHT, lw=0, zorder=0)
ax.step([0, 3, 9, 25, 52, 66], [0, 1, 2, 3, 4, 4], where="post", color=INK, lw=0.8, zorder=1)
for t, kind, y in ev:
    ax.plot([t], [y], zorder=3, **{"s": SETUP, "k": KNOWN, "u": UNREG}[kind])
for t, y, s in [(3, 1, "red fox"), (9, 2, "wild boar"), (25, 3, "roe deer"), (52, 4, "raccoon")]:
    ax.annotate("+ " + s, (t, y), xytext=(2.5, -2.5), textcoords="offset points", size=6.3, ha="left", va="top",
                color=GREY if t < 14 else INK)
ax.text(7, 4.62, "set-up", ha="center", va="top", size=6.3, color=GREY, style="italic")
ax.set_xlim(0, 66); ax.set_ylim(-0.25, 4.7)
ax.set_xticks([0, 14, 28, 42, 56]); ax.set_yticks(range(5))
ax.set_xlabel("Days since the first event at the site", labelpad=2); ax.set_ylabel("Classes in the site register", labelpad=2)
bare(ax)
hs = [plt.Line2D([], [], **SETUP), plt.Line2D([], [], **KNOWN), plt.Line2D([], [], **UNREG)]
ax.legend(hs, ["set-up sequence (not evaluated)", "known sequence", "unregistered sequence"], loc="lower right",
          bbox_to_anchor=(1.02, -0.02), frameon=False, fontsize=6.3, handletextpad=0.2, labelspacing=0.25, borderpad=0)

# ---------------- panel c: the two ways of choosing sequences ----------------
letter(1, 35, "c")
# (kind, probability on registered classes, classifier label)
S10 = [("u", 0.03, 2), ("u", 0.08, 2), ("k", 0.41, 1), ("u", 0.62, 1), ("k", 0.70, 0), ("k", 0.76, 1),
       ("k", 0.82, 0), ("k", 0.88, 0), ("k", 0.94, 0), ("k", 0.99, 0)]
ax = axes(8, 8, 76, 13)
for kind, p, lab in S10:
    ax.plot([p], [0], zorder=3, clip_on=False, **(KNOWN if kind == "k" else UNREG))
ax.axvline(0.515, color=INK, lw=0.6, ls=(0, (3, 2)))
ax.annotate("", xy=(0.0, 0.62), xytext=(0.505, 0.62), arrowprops=dict(arrowstyle="<->", lw=0.5, color=INK, shrinkA=0, shrinkB=0))
ax.text(0.25, 0.72, "reviewed (lowest 3 of 10)", ha="center", va="bottom", size=6.3)
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.4, 1.3); ax.set_yticks([])
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
ax.set_xlabel("Probability on registered classes", labelpad=2)
bare(ax, keep=("bottom",))
fig.text(8 / W, 34.2 / H, "Confidence-ranked alert", size=7, weight="bold", va="top")
fig.text(8 / W, 30.6 / H, "Recovered: 2 of 3 unregistered sequences", size=6.5, va="top")

ax = axes(117, 6, 40, 19)
LABS = ["red fox", "wild boar", "Procyonidae"]
rows = {0: [], 1: [], 2: []}
for i, (kind, p, lab) in enumerate(S10):
    rows[lab].append((i, kind))
PICK = {0: 7, 1: 5, 2: 0}  # index in S10 of the reviewed sequence of each stratum
for lab, seq in rows.items():
    for j, (i, kind) in enumerate(seq):
        ax.plot([j], [2 - lab], zorder=3, **(KNOWN if kind == "k" else UNREG))
        if PICK[lab] == i:
            ax.plot([j], [2 - lab], zorder=2, **RING)
ax.set_xlim(-0.6, 4.6); ax.set_ylim(-0.6, 2.6)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels(LABS); ax.set_xticks([])
ax.tick_params(axis="y", length=0, pad=3)
ax.set_xlabel("Sequences with that label", labelpad=3)
ax.set_ylabel("Classifier label", labelpad=3)
bare(ax, keep=("left",))
ax.plot([], [], **RING)
ax.legend([plt.Line2D([], [], **RING)], ["reviewed"], loc="upper right", bbox_to_anchor=(1.42, 1.0), frameon=False,
          fontsize=6.3, handletextpad=0.2, borderpad=0)
fig.text(101 / W, 34.2 / H, "Stratified review", size=7, weight="bold", va="top")
fig.text(101 / W, 30.6 / H, "Recovered: 1 of 2 unregistered species", size=6.5, va="top")

for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "fig_design." + ext), dpi=300)
print("ok")
