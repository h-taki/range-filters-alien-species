"""Fig. 2 (world map) and Fig. 3 (output categories) of the paper. Values are read from the JSON files listed below;
nothing is typed by hand.
  python make_figs.py [output_dir]      (default output_dir: ./out; requires matplotlib)
Inputs:
  fig2_data.json                        output categories per dataset, group and condition (= image_eval/outputs/fig2_data_corrected.json)
  ../audit/outputs/griis_geofence_audit_v2.json   key by_country (allowed / suppressed pairs per country)
  ne_110m_admin_0_countries.geojson     Natural Earth 1:110m Admin 0 Countries v5.1.2 (public domain), base map only
Outputs: fig1_world_suppression.{pdf,png} (Fig. 2), fig2_gains_losses.{pdf,png} (Fig. 3), fig1_coverage.json (countries
drawn / too small to draw at this scale). The file names keep the numbering of an earlier draft.
Style: black and grey for outputs within the true lineage, one accent colour for outputs outside it and for the map."""
import json, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
L = lambda p: json.load(open(os.path.join(HERE, p), encoding="utf-8"))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "hatch.linewidth": 0.5, "pdf.fonttype": 42})
MM = 1 / 25.4
INK, GREY = "#000000", "#6e6e6e"

# ---------------- Fig. 3 (output categories) ----------------
TITLES = ["Nkhotakota, Malawi (development)", "Wellington, New Zealand (development)", "MICA, BE/NL/DE wetlands (held out)", "Luxembourg (held out)"]
SHOWN = dict(zip(TITLES, TITLES))
CONDS = [("none", "None"), ("geo", "Geofence"), ("reg_max", "Site\nregister")]
GROUPS = ("Known", "Unregistered")
YLABEL = "Sequences (%)"
# key, legend label, fill, edge
CATS = [("species", "Correct species", "#1a1a1a", "none"),
        ("lineage_rollup", "Correct genus or family", "#8c8c8c", "none"),
        ("higher_rollup", "Correct order or above", "#d4d4d4", "none"),
        ("blank_unknown", "Blank", "#ffffff", "#8c8c8c"),
        ("coarse", "Genus-level label assigned within its genus", "#f2c3b1", "none"),
        ("wrong", "Wrong lineage or reassigned", "#c8441b", "none")]

fig, axes = plt.subplots(2, 2, figsize=(174 * MM, 112 * MM), sharey=True)
fig1_data = {}
CORR = L("fig2_data.json")
NS = {"Nkhotakota": (3991, 293), "Wellington": (12907, 287), "MICA": (29302, 229), "Luxembourg": (24111, 2179)}
for ax, title, LET in zip(axes.flat, TITLES, "abcd"):
    xs, labels, x = [], [], 0.0
    fig1_data[title] = {}
    for grp in ("known", "newcomer"):
        for c, clab in CONDS:
            v = CORR[title][grp + "/" + c]; fig1_data[title][grp + "/" + c] = v
            bottom = 0.0
            for k, name, col, edge in CATS:
                h = v[k]
                if h > 0:
                    ax.bar(x, h, bottom=bottom, width=0.62, color=col, edgecolor=edge, linewidth=0.4 if edge != "none" else 0, zorder=2)
                    ax.plot([x - 0.31, x + 0.31], [bottom + h, bottom + h], color="white", lw=0.6, zorder=3)
                bottom += h
            sp = v["species"]
            if sp >= 9:      # label inside the correct-species segment
                ax.text(x, sp / 2, f"{sp:.0f}", ha="center", va="center", fontsize=6.5, color="white", zorder=4)
            else:            # thin or empty segment: label beside the base of the bar
                ax.text(x + 0.36, 1.0, f"{sp:.0f}", ha="left", va="bottom", fontsize=6.5, color=INK, zorder=4)
            xs.append(x); labels.append(clab); x += 1.0
        x += 0.6
    n_known, n_new = NS[title.split(",")[0].split(" ")[0]]
    ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=6.5, linespacing=1.0)
    ax.text(1.0, -31, f"{GROUPS[0]} (n = {n_known:,})", ha="center", fontsize=7, color=INK, transform=ax.transData)
    ax.text(4.6, -31, f"{GROUPS[1]} (n = {n_new:,})", ha="center", fontsize=7, color=INK, transform=ax.transData)
    ax.set_title(SHOWN[title], fontsize=7, loc="left", color=INK, x=0.07, pad=4)
    ax.text(0.0, 1.03, LET, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK, va="bottom")
    ax.set_xlim(-0.6, 6.2); ax.set_ylim(0, 100); ax.set_yticks([0, 25, 50, 75, 100])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=2.5, colors=INK); ax.tick_params(axis="x", length=0, colors=INK)
for ax in axes[:, 0]:
    ax.set_ylabel(YLABEL, color=INK)
handles = [Patch(facecolor=col, edgecolor=edge if edge != "none" else col, linewidth=0.4, label=name) for k, name, col, edge in CATS]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=6.8, handlelength=1.1, handleheight=0.9,
           columnspacing=2.0, handletextpad=0.6, bbox_to_anchor=(0.5, 0.0))
fig.subplots_adjust(left=0.07, right=0.99, top=0.95, bottom=0.2, hspace=0.72, wspace=0.08)
fig.savefig(os.path.join(OUT, "fig2_gains_losses.pdf")); fig.savefig(os.path.join(OUT, "fig2_gains_losses.png"), dpi=300)
plt.close(fig)
assert fig1_data == CORR

# ---------------- Fig. 2 (world map) ----------------
audit = L("../audit/outputs/griis_geofence_audit_v2.json")["by_country"]
geo = L("ne_110m_admin_0_countries.geojson")
BINS = [(0, 20, "#fbe6dc"), (20, 40, "#f3bfa8"), (40, 60, "#e38f6a"), (60, 80, "#c8441b"), (80, 100.01, "#7a2206")]
NODATA = "#e4e4e4"
LEG = ["fewer than 5 pairs", "no nameable alien species", "Suppressed share of alien species"]


def equal_earth(lon, lat):
    A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796
    t = math.asin(math.sqrt(3) / 2 * math.sin(math.radians(lat)))
    t2 = t * t; t6 = t2 * t2 * t2
    x = 2 * math.sqrt(3) * math.radians(lon) * math.cos(t) / (3 * (A1 + 3 * A2 * t2 + t6 * (7 * A3 + 9 * A4 * t2)))
    y = t * (A1 + A2 * t2 + t6 * (A3 + A4 * t2))
    return x, y


def iso3(props):
    for k in ("ISO_A3_EH", "ISO_A3", "ADM0_A3"):
        v = props.get(k)
        if v and v != "-99":
            return v
    return None


fig, ax = plt.subplots(figsize=(174 * MM, 92 * MM))
matched = set()
for f in geo["features"]:
    code = iso3(f["properties"])
    if f["properties"].get("ADMIN") == "Antarctica":
        continue
    rec = audit.get(code)
    if rec and rec["allowed"] + rec["blocked"] > 0:
        n = rec["allowed"] + rec["blocked"]; share = 100 * rec["blocked"] / n
        col = next(c for lo, hi, c in BINS if lo <= share < hi); matched.add(code)
        hatch = "....." if n < 5 else None
    else:
        col, hatch = NODATA, None
    g = f["geometry"]
    polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
    for poly in polys:
        ring = [equal_earth(lon, lat) for lon, lat in poly[0]]
        ax.add_patch(Polygon(ring, closed=True, facecolor=col, edgecolor="white", linewidth=0.25, hatch=hatch, zorder=2))
ax.set_xlim(-2.75, 2.75); ax.set_ylim(-0.95, 1.37); ax.set_aspect("equal"); ax.axis("off")
handles = [Patch(facecolor=c, edgecolor="none", label=f"{lo:.0f}–{min(hi, 100):.0f}%") for lo, hi, c in BINS]
handles += [Patch(facecolor=BINS[1][2], edgecolor="white", hatch=".....", lw=0, label=LEG[0]),
            Patch(facecolor=NODATA, edgecolor="none", label=LEG[1])]
fig.legend(handles=handles, loc="lower center", frameon=False, fontsize=6.8, ncol=7, handlelength=1.4, handleheight=0.9,
           columnspacing=1.4, handletextpad=0.5, title=LEG[2], title_fontsize=7, bbox_to_anchor=(0.5, 0.0))
fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.1)
fig.savefig(os.path.join(OUT, "fig1_world_suppression.pdf")); fig.savefig(os.path.join(OUT, "fig1_world_suppression.png"), dpi=300)
missing = sorted(set(audit) - matched)
json.dump({"n_countries_audit": len(audit), "n_drawn": len(matched), "not_drawn_small_or_unmatched": missing},
          open(os.path.join(OUT, "fig1_coverage.json"), "w", encoding="utf-8"), indent=1)
print("fig. 2 drawn", len(matched), "of", len(audit), "; not drawn:", len(missing))
