"""Schematic figure (study design), version 4 (2026-11-30): panels stacked vertically, drawn at the text width (131 mm) so that lettering prints at 8-8.5 pt.
(a) output of one sequence under the restriction conditions and assignment rules, (b) site register over time,
(c) the confidence-ranked alert. Invented example, no data are read.
Fig. 1 of the paper. Usage: python figures/make_fig_design_v4.py [ja]   (writes fig_design_v4.pdf/png, or fig_design_v4_ja.* with 'ja')
Drawn with ordinary axes in black and grey, with one accent colour for unregistered sequences."""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

JA = len(sys.argv) > 1 and sys.argv[1] == "ja"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(OUT, exist_ok=True)
FONT = ["Yu Gothic", "Meiryo", "MS Gothic", "Arial"] if JA else ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": FONT,
                     "font.size": 9, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "pdf.fonttype": 42})
T = {  # text in English / Japanese
    "head1": ("Sequence of a raccoon in Luxembourg (species not allowed by the geofence).",
              "ルクセンブルクのアライグマのシーケンス（ジオフェンスで許可されていない種）"),
    "head2": ("Site register: red fox, wild boar, roe deer.", "地点登録簿：アカギツネ、イノシシ、ノロジカ"),
    "ranks": (["Other species", "Order", "Family", "Species"], ["ほかの種", "目", "科", "種"]),
    "cond": (["None", "Geofence", "Site register,\ncandidate\nmaximum", "Site register,\nancestor\nmapping"],
             ["絞り込みなし", "ジオフェンス", "地点登録簿、\n候補最大則", "地点登録簿、\n祖先対応則"]),
    "outs": ([("raccoon", "correct species"), ("Procyonidae", "correct family"), ("wild boar", "reassignment"),
              ("Carnivora", "correct order")],
             [("アライグマ", "正しい種"), ("アライグマ科", "正しい科"), ("イノシシ", "付け替え"), ("食肉目", "正しい目")]),
    "lineage": ("True lineage", "真の系統"),
    "adds": (["red fox", "wild boar", "roe deer", "raccoon"], ["アカギツネ", "イノシシ", "ノロジカ", "アライグマ"]),
    "setup": ("set-up", "立ち上げ"),
    "bx": ("Days since the first event at the site", "地点で最初のイベントからの日数"),
    "by": ("Classes in the site register", "地点登録簿のクラス数"),
    "leg": (["set-up sequence\n(not evaluated)", "known sequence", "unregistered sequence"],
            ["立ち上げ期間\n（評価しない）", "既知シーケンス", "未登録シーケンス"]),
    "rev": ("reviewed (lowest 3 of 10)", "確認する（低いほうから 3 つ）"),
    "cx": ("Probability on registered classes", "登録済みのクラスに載っている確率"),
    "ctitle": ("Confidence-ranked alert", "確信度順位アラート"),
    "csub": ("Recovered: 2 of 3 unregistered sequences", "回収：未登録シーケンス 3 つのうち 2 つ"),
}
L = 1 if JA else 0
t = lambda k: T[k][L]

MM = 1 / 25.4
INK, GREY, LIGHT, ACC = "#000000", "#6e6e6e", "#e9e9e9", "#c8441b"
S = 131.0 / 174.0  # layout below is in mm of a 174 mm figure, scaled to 131 mm; type sizes are not scaled
W, H = 174.0, 182.0
fig = plt.figure(figsize=(W * S * MM, H * S * MM))
FS, FS2 = 8.5, 8.0


def axes(x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])


def bare(ax, keep=("left", "bottom")):
    for sp in ("left", "bottom", "top", "right"):
        ax.spines[sp].set_visible(sp in keep)
    ax.tick_params(colors=INK, labelsize=FS2)


def letter(x, y, s):
    fig.text(x / W, y / H, s, weight="bold", size=10, va="top", ha="left")


KNOWN = dict(marker="o", ms=5.2, mfc=INK, mec=INK, mew=0.7, ls="none")
UNREG = dict(marker="o", ms=5.2, mfc="white", mec=ACC, mew=1.3, ls="none")
SETUP = dict(marker="o", ms=3.8, mfc=GREY, mec=GREY, mew=0.6, ls="none")

# ---------------- panel a ----------------
letter(1, H - 1, "a")
fig.text(8 / W, (H - 1.5) / H, t("head1"), size=FS, va="top", ha="left")
fig.text(8 / W, (H - 6.5) / H, t("head2"), size=FS, va="top", ha="left")
ax = axes(42, 118, 122, 38)
OUTP = [(3, False), (2, False), (0, True), (1, False)]
for y in (1, 2, 3):
    ax.axhline(y, color=LIGHT, lw=0.6, zorder=0)
ax.axhline(0.5, color=INK, lw=0.6, zorder=0)
ax.axhline(0, color=LIGHT, lw=0.6, zorder=0)
for i, ((y, wrong), (out, cat)) in enumerate(zip(OUTP, t("outs"))):
    ax.plot([i, i], [3, y], color=GREY, lw=0.7, ls=(0, (2, 1.5)), zorder=1)
    ax.plot([i], [3], marker="o", ms=4.0, mfc="white", mec=GREY, mew=0.7, zorder=2)
    ax.plot([i], [y], zorder=3, **(UNREG if wrong else KNOWN))
    ax.annotate(out, (i, y), xytext=(6, 0), textcoords="offset points", va="center", ha="left", size=FS2,
                color=ACC if wrong else INK)
    ax.text(i, -0.75, cat, ha="center", va="top", size=FS2, color=ACC if wrong else GREY, style="italic")
ax.set_xlim(-0.4, 3.8); ax.set_ylim(-0.45, 3.45)
ax.set_yticks(range(4)); ax.set_yticklabels(t("ranks"))
ax.set_xticks(range(4)); ax.set_xticklabels(t("cond"), linespacing=1.05)
ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0, pad=3); ax.tick_params(axis="y", length=0, pad=4)
bare(ax, keep=())
ax.text(-0.02, 1.03, t("lineage"), transform=ax.transAxes, size=FS2, color=GREY, ha="right", va="bottom", style="italic")

# ---------------- panel b ----------------
letter(1, 101, "b")
ax = axes(24, 57, 86, 41)
ev = [(3, "s", 0), (9, "s", 1), (18, "k", 2), (25, "u", 2), (33, "k", 3), (41, "k", 3), (52, "u", 3), (60, "k", 4)]
ax.axvspan(0, 14, color=LIGHT, lw=0, zorder=0)
ax.step([0, 3, 9, 25, 52, 66], [0, 1, 2, 3, 4, 4], where="post", color=INK, lw=0.9, zorder=1)
for x, kind, y in ev:
    ax.plot([x], [y], zorder=3, **{"s": SETUP, "k": KNOWN, "u": UNREG}[kind])
for (x, y), s in zip([(3, 1), (9, 2), (25, 3), (52, 4)], t("adds")):
    ax.annotate("+ " + s, (x, y), xytext=(3, -3), textcoords="offset points", size=FS2, ha="left", va="top",
                color=GREY if x < 14 else INK)
ax.text(7, 4.68, t("setup"), ha="center", va="top", size=FS2, color=GREY, style="italic")
ax.set_xlim(0, 66); ax.set_ylim(-0.25, 4.75)
ax.set_xticks([0, 14, 28, 42, 56]); ax.set_yticks(range(5))
ax.set_xlabel(t("bx"), labelpad=3); ax.set_ylabel(t("by"), labelpad=3)
bare(ax)
hs = [plt.Line2D([], [], **SETUP), plt.Line2D([], [], **KNOWN), plt.Line2D([], [], **UNREG)]
fig.legend(hs, t("leg"), loc="center left", bbox_to_anchor=(117 / W, 78 / H), frameon=False, fontsize=FS2,
           handletextpad=0.4, labelspacing=0.8, borderpad=0)

# ---------------- panel c ----------------
letter(1, 41, "c")
fig.text(8 / W, 40.5 / H, t("ctitle"), size=FS, weight="bold", va="top")
fig.text(8 / W, 35.5 / H, t("csub"), size=FS2, va="top")
S10 = [("u", 0.03), ("u", 0.08), ("k", 0.41), ("u", 0.62), ("k", 0.70), ("k", 0.76),
       ("k", 0.82), ("k", 0.88), ("k", 0.94), ("k", 0.99)]
ax = axes(10, 16, 156, 13)
for kind, p in S10:
    ax.plot([p], [0], zorder=3, clip_on=False, **(KNOWN if kind == "k" else UNREG))
ax.axvline(0.515, color=INK, lw=0.7, ls=(0, (3, 2)))
ax.annotate("", xy=(0.0, 0.62), xytext=(0.505, 0.62), arrowprops=dict(arrowstyle="<->", lw=0.6, color=INK, shrinkA=0, shrinkB=0))
ax.text(0.25, 0.72, t("rev"), ha="center", va="bottom", size=FS2)
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.4, 1.3); ax.set_yticks([])
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
ax.set_xlabel(t("cx"), labelpad=3)
bare(ax, keep=("bottom",))

name = "fig_design_v4_ja" if JA else "fig_design_v4"
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, name + "." + ext), dpi=300)
print("ok")
