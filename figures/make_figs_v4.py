"""Figs. 2, 3 and 4 drawn at the text width of the manuscript (131 mm), so that lettering prints at 8-9 pt.
Values are read from the JSON files of the repository; nothing is typed by hand.
Usage: python figures/make_figs_v4.py [ja]  (writes fig2_map_v4, fig3_outputs_v4, fig4_alert_v4 .pdf/.png; '_ja' with 'ja')
Fig. 3 uses horizontal stacked bars so that condition labels can be written out in full."""
import json, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch

JA = len(sys.argv) > 1 and sys.argv[1] == "ja"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
REPO = os.path.dirname(HERE)
FIGD = os.path.join(REPO, "figures")
L = lambda p: json.load(open(p, encoding="utf-8"))
FONT = ["Yu Gothic", "Meiryo", "MS Gothic", "Arial"] if JA else ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": FONT, "font.size": 8.5,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "hatch.linewidth": 0.5, "pdf.fonttype": 42})
MM = 1 / 25.4
INK, GREY = "#000000", "#6e6e6e"
W = 131.0
SUF = "_ja" if JA else ""
J = lambda en, ja: ja if JA else en


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, name + SUF + "." + ext), dpi=300)
    plt.close(fig)


# ---------------- Fig. 3: output categories (horizontal stacked bars, 2 x 2) ----------------
TITLES = ["Nkhotakota, Malawi (development)", "Wellington, New Zealand (development)",
          "MICA, BE/NL/DE wetlands (held out)", "Luxembourg (held out)"]
SHOWN = [J("Nkhotakota (development)", "Nkhotakota（開発用）"),
         J("Wellington (development)", "Wellington（開発用）"),
         J("MICA (held out)", "MICA（検証用）"),
         J("Luxembourg (held out)", "Luxembourg（検証用）")]
CONDS = [("none", J("None", "絞り込みなし")), ("geo", J("Geofence", "ジオフェンス")), ("reg_max", J("Site register", "地点登録簿"))]
GROUPS = (J("Known", "既知"), J("Unregistered", "未登録"))
CATS = [("species", J("Correct species", "正しい種"), "#1a1a1a", "none"),
        ("lineage_rollup", J("Correct genus or family", "正しい属または科"), "#8c8c8c", "none"),
        ("higher_rollup", J("Correct order or above", "正しい目以上"), "#d4d4d4", "none"),
        ("blank_unknown", J("Blank", "空白"), "#ffffff", "#8c8c8c"),
        ("coarse", J("Coarse annotation assigned within its taxon", "粗い階級の注釈を、その分類群の中の種に割り当て"), "#f2c3b1", "none"),
        ("wrong", J("Wrong lineage or reassigned", "系統の外、または付け替え"), "#c8441b", "none")]
CORR = L(os.path.join(FIGD, "fig2_data.json"))
NS = {"Nkhotakota": (3991, 293), "Wellington": (12907, 287), "MICA": (29302, 229), "Luxembourg": (24111, 2179)}
H3 = 127.0
fig = plt.figure(figsize=(W * MM, H3 * MM))
LABW, PW, GAP = 24.0, 46.0, 8.0
ROWS = [(68.0, 44.0), (13.0 + 12.0, 44.0)]  # (bottom, height) in mm for the top and bottom rows
ROWS = [(80.0, 38.0), (25.0, 38.0)]
YH = [0.0, 1.0, 2.0, 3.0, 4.4, 5.4, 6.4, 7.4]  # group header, three bars, group header, three bars
used = {}
for i, (title, shown) in enumerate(zip(TITLES, SHOWN)):
    r, c = divmod(i, 2)
    x0 = LABW + c * (PW + GAP)
    y0, h = ROWS[r]
    ax = fig.add_axes([x0 / W, y0 / H3, PW / W, h / H3])
    used[title] = {}
    n_k, n_u = NS[title.split(",")[0].split(" ")[0]]
    ys = []
    for g, grp in enumerate(("known", "newcomer")):
        hy = YH[4 * g]
        ax.text(0, hy + 0.15, f"{GROUPS[g]} (n = {(n_k, n_u)[g]:,})", ha="left", va="center", size=8, color=INK, style="italic")
        for j, (cnd, lab) in enumerate(CONDS):
            y = YH[4 * g + 1 + j]; ys.append((y, lab))
            v = CORR[title][grp + "/" + cnd]; used[title][grp + "/" + cnd] = v
            left = 0.0
            for k, name, col, edge in CATS:
                w = v[k]
                if w > 0:
                    ax.barh(y, w, left=left, height=0.72, color=col, edgecolor=edge, linewidth=0.5 if edge != "none" else 0, zorder=2)
                    ax.plot([left + w, left + w], [y - 0.36, y + 0.36], color="white", lw=0.7, zorder=3)
                left += w
            sp = v["species"]
            if sp >= 12:
                ax.text(sp / 2, y, f"{sp:.0f}", ha="center", va="center", size=8, color="white", zorder=4)
            else:
                # small value: written just right of the correct-species segment, with no background box;
                # white on a dark segment, black on a pale one
                xt, acc, under = sp + 1.2, 0.0, "wrong"
                for k2, _n, _c, _e in CATS:
                    acc += v[k2]
                    if xt + 1.5 < acc:
                        under = k2
                        break
                dark = under in ("species", "lineage_rollup", "wrong")
                ax.text(xt, y, f"{sp:.0f}", ha="left", va="center", size=8, color="white" if dark else INK, zorder=4)
    ax.set_ylim(7.95, -0.55); ax.set_xlim(0, 100)
    ax.set_yticks([y for y, _ in ys])
    ax.set_yticklabels([lab for _, lab in ys] if c == 0 else [])
    ax.tick_params(axis="y", length=0, pad=3)
    ax.set_xticks([0, 25, 50, 75, 100])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    if r == 1:
        ax.set_xlabel(J("Sequences (%)", "シーケンス（%）"), labelpad=2)
    fig.text((x0 - (LABW - 2 if c == 0 else 0)) / W, (y0 + h + 6.5) / H3, "abcd"[i], weight="bold", size=10, va="top")
    fig.text((x0 - (LABW - 6.5 if c == 0 else -4.5)) / W, (y0 + h + 6.3) / H3, shown, size=8.5, va="top")
assert used == CORR
handles = [Patch(facecolor=col, edgecolor=edge if edge != "none" else col, linewidth=0.5, label=name) for k, name, col, edge in CATS]
fig.legend(handles=handles, loc="lower left", ncol=2, frameon=False, fontsize=8, handlelength=1.3, handleheight=1.0,
           columnspacing=1.5, handletextpad=0.5, labelspacing=0.35, bbox_to_anchor=(2 / W, 0.0))
save(fig, "fig3_outputs_v4")

# ---------------- Fig. 2: world map ----------------
audit = L(os.path.join(REPO, "audit", "outputs", "griis_geofence_audit_v2.json"))["by_country"]
geo = L(os.path.join(FIGD, "ne_110m_admin_0_countries.geojson"))
BINS = [(0, 20, "#fbe6dc"), (20, 40, "#f3bfa8"), (40, 60, "#e38f6a"), (60, 80, "#c8441b"), (80, 100.01, "#7a2206")]
NODATA = "#e4e4e4"
LEG = [J("fewer than 5 pairs", "5 組未満"), J("no nameable alien species", "種名を出せる組なし"),
       J("Suppressed share of alien species", "外来種のうち種名が抑制される割合")]


def equal_earth(lon, lat):
    A1, A2, A3, A4 = 1.340264, -0.081106, 0.000893, 0.003796
    t = math.asin(math.sqrt(3) / 2 * math.sin(math.radians(lat)))
    t2 = t * t; t6 = t2 * t2 * t2
    x = 2 * math.sqrt(3) * math.radians(lon) * math.cos(t) / (3 * (A1 + 3 * A2 * t2 + t6 * (7 * A3 + 9 * A4 * t2)))
    return x, t * (A1 + A2 * t2 + t6 * (A3 + A4 * t2))


def iso3(props):
    for k in ("ISO_A3_EH", "ISO_A3", "ADM0_A3"):
        v = props.get(k)
        if v and v != "-99":
            return v
    return None


EUR = (-12.0, 42.0, 34.0, 71.5)  # lon min, lon max, lat min, lat max of panel b


def proj_box(lo0, lo1, la0, la1):
    xs = [equal_earth(lo, la)[0] for lo in (lo0, lo1) for la in (la0, la1)]
    return min(xs), max(xs), equal_earth(0, la0)[1], equal_earth(0, la1)[1]


WX, WY = (-2.66, 2.66), (-1.03, 1.31)
ex0, ex1, ey0, ey1 = proj_box(*EUR)
hw = W * (WY[1] - WY[0]) / (WX[1] - WX[0])           # height of the world panel at full width (mm)
EW = 82.0                                            # width of the Europe panel (mm)
he = EW * (ey1 - ey0) / (ex1 - ex0)
LEGH, GAP2, TOP = 2.0, 6.0, 4.0
H2 = LEGH + he + GAP2 + hw + TOP
fig = plt.figure(figsize=(W * MM, H2 * MM))
axw = fig.add_axes([0, (LEGH + he + GAP2) / H2, 1, hw / H2])
axe = fig.add_axes([(W - EW - 1) / W, LEGH / H2, EW / W, he / H2])
for f in geo["features"]:
    if f["properties"].get("ADMIN") == "Antarctica":
        continue
    rec = audit.get(iso3(f["properties"]))
    if rec and rec["allowed"] + rec["blocked"] > 0:
        n = rec["allowed"] + rec["blocked"]; share = 100 * rec["blocked"] / n
        col = next(cc for lo, hi, cc in BINS if lo <= share < hi); hatch = "....." if n < 5 else None
    else:
        col, hatch = NODATA, None
    g = f["geometry"]
    for poly in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]):
        ring = [equal_earth(lon, lat) for lon, lat in poly[0]]
        for ax, lw in ((axw, 0.25), (axe, 0.4)):
            ax.add_patch(Polygon(ring, closed=True, facecolor=col, edgecolor="white", linewidth=lw, hatch=hatch, zorder=2))
lo0, lo1, la0, la1 = EUR
edge = [(lo, la0) for lo in range(int(lo0), int(lo1) + 1)] + [(lo1, la) for la in (la0, la1)] + \
       [(lo, la1) for lo in range(int(lo1), int(lo0) - 1, -1)] + [(lo0, la1), (lo0, la0)]
axw.plot(*zip(*[equal_earth(lo, la) for lo, la in edge]), color=INK, lw=0.6, zorder=3)
axw.set_xlim(*WX); axw.set_ylim(*WY); axw.set_aspect("equal"); axw.axis("off")
axe.set_xlim(ex0, ex1); axe.set_ylim(ey0, ey1); axe.set_aspect("equal")
axe.set_xticks([]); axe.set_yticks([])
for sp in axe.spines.values():
    sp.set_linewidth(0.6)
fig.text(0.0, 1.0, "a", weight="bold", size=10, va="top")
fig.text(0.0, (LEGH + he + 1.5) / H2, "b", weight="bold", size=10, va="top")
axe.text(0.02, 0.98, J("Europe", "ヨーロッパ"), transform=axe.transAxes, size=8.5, va="top", ha="left", bbox=dict(fc="white", ec="none", pad=1.5))
handles = [Patch(facecolor=cc, edgecolor="none", label=f"{lo:.0f}–{min(hi, 100):.0f}%") for lo, hi, cc in BINS]
handles += [Patch(facecolor=BINS[1][2], edgecolor="white", hatch=".....", lw=0, label=LEG[0]),
            Patch(facecolor=NODATA, edgecolor="none", label=LEG[1])]
leg = fig.legend(handles=handles, loc="center left", frameon=False, fontsize=8, ncol=1, handlelength=1.4, handleheight=1.0,
                 handletextpad=0.5, labelspacing=0.55, title=LEG[2].replace(" of ", "\nof ") if not JA else LEG[2].replace("うち", "うち\n"),
                 title_fontsize=8.5, bbox_to_anchor=(3 / W, (LEGH + he / 2) / H2))
leg._legend_box.align = "left"
save(fig, "fig2_map_v4")

# ---------------- Fig. 4: alert recall against budget (2 x 2) ----------------
D = L(os.path.join(REPO, "image_eval", "outputs", "corrected.json"))
SETS = [("nkhotakota", J("Nkhotakota (development)", "Nkhotakota（開発用）")), ("wellington", J("Wellington (development)", "Wellington（開発用）")),
        ("mica", J("MICA (held out)", "MICA（検証用）")), ("lux", J("Luxembourg (held out)", "Luxembourg（検証用）"))]
B = ["2", "5", "10", "20", "30"]; X = [int(b) for b in B]
fig, axes = plt.subplots(2, 2, figsize=(W * MM, 106 * MM), sharex=True, sharey=True)
for ax, (key, title), let in zip(axes.flat, SETS, "abcd"):
    a = [D[key]["alerts"]["curve"][b]["recall"] for b in B]
    ax.plot([0, 30], [0, 30], color=GREY, lw=0.8, ls=(0, (4, 2)))
    ax.plot(X, a, color=INK, lw=1.0, marker="o", ms=3.8)
    ax.set_title(title, fontsize=8.5, loc="left", pad=4)
    ax.text(-0.16, 1.07, let, transform=ax.transAxes, weight="bold", size=10, va="bottom")
    ax.set_xlim(0, 32); ax.set_ylim(0, 100); ax.set_xticks([0, 10, 20, 30]); ax.set_yticks([0, 25, 50, 75, 100])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
for ax in axes[1]:
    ax.set_xlabel(J("Sequences reviewed (%)", "確認したシーケンスの割合（%）"))
for ax in axes[:, 0]:
    ax.set_ylabel(J("Unregistered sequences\nrecovered (%)", "回収できた\n未登録シーケンス（%）"))
h = [plt.Line2D([], [], color=INK, lw=1.0, marker="o", ms=3.8), plt.Line2D([], [], color=GREY, lw=0.8, ls=(0, (4, 2)))]
fig.legend(h, [J("Alert", "アラート"), J("Random review (expected)", "無作為の確認（期待値）")], loc="upper center", ncol=2,
           frameon=False, fontsize=8, handlelength=2.4, columnspacing=2.5, bbox_to_anchor=(0.56, 1.0))
fig.subplots_adjust(left=0.15, right=0.98, top=0.86, bottom=0.11, wspace=0.12, hspace=0.38)
save(fig, "fig4_alert_v4")
print("ok")
