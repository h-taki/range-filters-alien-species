"""Figure : recall of unregistered sequences against the review budget for the
confidence-ranked alert, four datasets. Values are read from corrected.json (alerts.curve.[budget].recall).
Fig. 4 of the paper. Usage: python figures/make_fig_review_slim.py [path to corrected.json] (written to figures/out/)"""
import json, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "image_eval", "outputs", "corrected.json")
D = json.load(open(SRC, encoding="utf-8"))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "pdf.fonttype": 42})
MM = 1 / 25.4
INK, GREYL = "#000000", "#6e6e6e"
SETS = [("nkhotakota", "Nkhotakota\n(development)"), ("wellington", "Wellington\n(development)"),
        ("mica", "MICA\n(held out)"), ("lux", "Luxembourg\n(held out)")]
B = ["2", "5", "10", "20", "30"]
X = [int(b) for b in B]
fig, axes = plt.subplots(1, 4, figsize=(174 * MM, 50 * MM), sharex=True, sharey=True)
used = {}
for j, (key, title) in enumerate(SETS):
    a = [D[key]["alerts"]["curve"][b]["recall"] for b in B]
    used[key] = a
    ax = axes[j]
    ax.plot([0, 30], [0, 30], color=GREYL, lw=0.7, ls=(0, (4, 2)))
    ax.plot(X, a, color=INK, lw=0.9, marker="o", ms=3.0)
    ax.set_title(title, fontsize=7, color=INK, pad=3)
    ax.set_xlim(0, 32); ax.set_ylim(0, 100); ax.set_xticks([0, 10, 20, 30]); ax.set_yticks([0, 25, 50, 75, 100])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=2.5, colors=INK)
axes[0].set_ylabel("Unregistered sequences\nrecovered (%)")
fig.supxlabel("Sequences reviewed (%)", fontsize=7, y=0.02)
h = [plt.Line2D([], [], color=INK, lw=0.9, marker="o", ms=3.0), plt.Line2D([], [], color=GREYL, lw=0.7, ls=(0, (4, 2)))]
axes[0].legend(h, ["Alert", "Random review (expected)"], loc="upper left", frameon=False, fontsize=6.3,
               handlelength=2.4, labelspacing=0.25, borderpad=0, borderaxespad=0.3)
fig.subplots_adjust(left=0.105, right=0.99, top=0.84, bottom=0.2, wspace=0.12)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "fig_review_slim." + ext), dpi=300)
json.dump(used, open(os.path.join(OUT, "fig_review_slim_data.json"), "w", encoding="utf-8"), indent=1)
print("ok")
