"""Figure: recall against the review budget for the two review strategies, four datasets.
Values are read from corrected.json (output of image_eval/fix_analyze.py); nothing is typed by hand.
Usage: python figures/make_fig_review.py [path to corrected.json] (default: image_eval/outputs/corrected.json;
written to figures/out/)
Top row: confidence-ranked alert, recall of unregistered sequences (alerts.curve.[budget].recall), with the
expectation of a uniform random review (recall = budget) as reference.
Bottom row: per-site recall of unregistered species (review.main.[budget].{stratified, random, classifier})."""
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
INK, INK2, GRID = "#000000", "#000000", "#e9e9e9"
BLUE, ORANGE, GREYL = "#000000", "#c8441b", "#6e6e6e"
SETS = [("nkhotakota", "Nkhotakota\n(development)"), ("wellington", "Wellington\n(development)"),
        ("mica", "MICA\n(held out)"), ("lux", "Luxembourg\n(held out)")]
B = ["2", "5", "10", "20", "30"]
X = [int(b) for b in B]

fig, axes = plt.subplots(2, 4, figsize=(174 * MM, 84 * MM), sharex=True, sharey=True)
used = {}
for j, (key, title) in enumerate(SETS):
    d = D[key]
    a = [d["alerts"]["curve"][b]["recall"] for b in B]
    s = [d["review"]["main"][b]["stratified"] for b in B]
    r = [d["review"]["main"][b]["random"] for b in B]
    c = d["review"]["main"]["20"]["classifier"]
    used[key] = {"alert": a, "stratified": s, "random": r, "classifier": c}
    ax = axes[0, j]
    ax.plot([0, 30], [0, 30], color=GREYL, lw=0.7, ls=(0, (4, 2)), label="Random review (expected)")
    ax.plot(X, a, color=BLUE, lw=0.9, marker="o", ms=3.0, label="Confidence-ranked alert")
    ax.set_title(title, fontsize=7, color=INK, pad=3)
    ax = axes[1, j]
    ax.axhline(c, color=ORANGE, lw=0.8, ls=(0, (1, 1.5)), label="Classifier alone, no review")
    ax.plot(X, r, color=GREYL, lw=0.7, ls=(0, (4, 2)), marker="s", ms=2.8, mfc="white", mew=0.7, label="Random review")
    ax.plot(X, s, color=BLUE, lw=0.9, marker="o", ms=3.0, label="Stratified review")
for ax in axes.flat:
    ax.set_xlim(0, 32); ax.set_ylim(0, 100); ax.set_xticks([0, 10, 20, 30]); ax.set_yticks([0, 25, 50, 75, 100])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=2.5, colors=INK2)
axes[0, 0].set_ylabel("Unregistered sequences\nrecovered (%)")
axes[1, 0].set_ylabel("Unregistered species\nrecovered per site (%)")
fig.text(0.012, 0.965, "a", weight="bold", size=9); fig.text(0.012, 0.47, "b", weight="bold", size=9)
fig.supxlabel("Sequences reviewed (%)", fontsize=7, y=0.012)
h0, l0 = axes[0, 0].get_legend_handles_labels(); h1, l1 = axes[1, 0].get_legend_handles_labels()
kw = dict(frameon=False, fontsize=6.3, handlelength=2.4, labelspacing=0.25, borderpad=0, borderaxespad=0.3)
axes[0, 0].legend([h0[1], h0[0]], ["Alert", "Random review (expected)"], loc="upper left", **kw)
axes[1, 3].legend([h1[2], h1[1], h1[0]], ["Stratified review", "Random review", "Classifier alone"], loc="lower right", **kw)
fig.subplots_adjust(left=0.105, right=0.99, top=0.9, bottom=0.11, wspace=0.12, hspace=0.2)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "fig_review." + ext), dpi=300)
json.dump(used, open(os.path.join(OUT, "fig_review_data.json"), "w", encoding="utf-8"), indent=1)
print("ok")
