"""Draw Figures 1, 3 and 8 of the IQGAP1 rs2074585 paper from the tables in this repository.

    python3 code/make_figures_1_3_8.py

Python 3.8+ with numpy, pandas and matplotlib. Writes three PNG files to figures/.
"""
from pathlib import Path
from statistics import NormalDist

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
BLUE, ORANGE, GREY, RULE, GRID, BAR = "#1f4e79", "#b35806", "#6B6B6B", "#c4c4c4", "#e6e6e6", "#4d4d4d"

# SpliceAI acceptor probability (G allele, A allele) at the two sites, as given in the paper.
# The screen code that produced them is not in this repository yet.
ACCEPTOR = {"Upstream site\n(16 nt early)": (0.52, 0.00), "Annotated\nexon 17 site": (0.91, 0.97)}


def set_style():
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
        "figure.dpi": 200, "axes.linewidth": 0.6, "patch.linewidth": 0.6,
        "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    })


def letter(ax, text, dx, dy):
    ax.text(dx, dy, text, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")


def se_from_p(nes, p):
    """Standard error worked back from an effect size and its two-sided p-value."""
    z = np.array([-NormalDist().inv_cdf(max(float(x), 1e-300) / 2) for x in p])
    return np.abs(np.asarray(nes, float)) / z


def fig1():
    d = pd.read_csv(REPO / "data/screen/splice_hits_21_variants.csv")
    d = d.sort_values("sai_max", ascending=False).reset_index(drop=True)
    short = {"asthma": "asthma", "allergic_rhinitis": "AR", "atopic_dermatitis": "AD",
             "allergic_disease_combined": "allergic disease"}
    known = {"IL33", "GSDMB"}  # the two splice variants known before the screen
    y = np.arange(len(d))[::-1]
    fig, ax = plt.subplots(figsize=(4.9, 7.0))
    ax.hlines(y, 0, d[["sai_max", "pg_max_unmasked"]].max(axis=1), color=RULE, lw=0.9, zorder=1)
    ax.plot(d.sai_max, y, "o", ms=6, color=BLUE, label="SpliceAI", zorder=3)
    ax.plot(d.pg_max_unmasked, y, "D", ms=5.2, mfc="white", mec=ORANGE, mew=1.3, label="Pangolin (no masking)", zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([rf"$\it{{{g}}}$ {r}" + (" \u2020" if g in known else "") for g, r in zip(d.gene, d.rsid)], fontsize=8)
    for yi, tr in zip(y, d.traits):
        ax.text(1.07, yi, ", ".join(short[t] for t in tr.split(";")), va="center", ha="left", fontsize=8, color=GREY, clip_on=False)
    ax.text(1.07, len(d) - 0.25, "Trait", va="center", ha="left", fontsize=9, clip_on=False)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xticks([0, 0.2, 0.5, 0.8, 1.0])
    ax.set_ylim(-0.7, len(d) + 0.2)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Largest predicted change in splice-site probability")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.075), ncols=2, handletextpad=0.4, columnspacing=2.0)
    return fig


def fig3_table():
    s = pd.read_csv(REPO / "data/screen/gtex_v8_sqtl_records.csv").drop_duplicates()
    j = s[(s.rsid == "rs2074585") & s.phenotypeId.str.contains("90466091:90466269")].copy()
    j["se"] = se_from_p(j.nes, j.pValue)
    e = pd.read_csv(REPO / "data/screen/gtex_v8_eqtl_rs2074585.csv")
    e = e[e.geneSymbol == "IQGAP1"].copy()
    e["se"] = se_from_p(e.nes, e.pValue)
    m = j.set_index("tissue")[["nes", "se"]].add_prefix("j_")
    return m.join(e.set_index("tissueSiteDetailId")[["nes", "se"]].add_prefix("e_"), how="left").sort_values("j_nes")


def fig3():
    m = fig3_table()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw=dict(width_ratios=[1, 1.9], wspace=0.9))
    g = [v[0] for v in ACCEPTOR.values()]
    a = [v[1] for v in ACCEPTOR.values()]
    x = np.arange(2)
    w = 0.34
    ax1.bar(x - w / 2, g, w, color=BAR, label="G allele (reference)")
    ax1.bar(x + w / 2, a, w, facecolor="white", edgecolor=BAR, linewidth=1.0, hatch="////", label="A allele")
    ax1.plot([x[0] + 0.02, x[0] + w - 0.02], [0.004, 0.004], color=BAR, lw=1.6)  # stub that marks the zero bar
    ax1.text(x[0] - w / 2, g[0] + 0.025, f"{g[0]:.2f}", ha="center", va="bottom", fontsize=8)
    ax1.text(x[0] + w / 2, 0.03, f"{a[0]:.2f}", ha="center", va="bottom", fontsize=8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(list(ACCEPTOR))
    ax1.set_ylim(0, 1.08)
    ax1.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_ylabel("Predicted acceptor probability (SpliceAI)")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 1.22), ncols=1, handlelength=1.4, borderaxespad=0)
    letter(ax1, "a", -0.34, 1.2)
    y = np.arange(len(m))
    ax2.errorbar(m.j_nes, y + 0.14, xerr=1.96 * m.j_se, fmt="o", ms=4, color=BLUE, ecolor=BLUE, elinewidth=0.8,
                 capsize=0, label="Use of the annotated exon 17 junction")
    ok = m.e_nes.notna().values
    ax2.errorbar(m.e_nes[ok], y[ok] - 0.14, xerr=1.96 * m.e_se[ok], fmt="s", ms=3.6, mfc="white", mec=ORANGE,
                 color=ORANGE, ecolor=ORANGE, elinewidth=0.8, capsize=0, label=r"$\it{IQGAP1}$ expression")
    ax2.set_yticks(y)
    ax2.set_yticklabels([t.replace("_", " ").replace("Gastroesophageal", "GE") for t in m.index])
    ax2.set_ylim(-0.7, len(m) - 0.3)
    ax2.set_xlim(-0.05, 1.05)
    ax2.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax2.set_xlabel("Effect of each A allele (GTEx release 8 effect size, 95% interval)")
    ax2.grid(axis="x", color=GRID, lw=0.5)
    ax2.set_axisbelow(True)
    ax2.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.22), ncols=1, handlelength=1.2, borderaxespad=0)
    letter(ax2, "b", -0.62, 1.2)
    return fig


FIG8_LABELS = {
    "GCST90474566": "UKB WGS 2025, basophil %", "GCST90002380": "Vuckovic 2020, basophil %",
    "GCST90002379": "Vuckovic 2020, basophil count", "GCST90474541": "UKB WGS 2025, basophil count",
    "GCST90002296": "Chen 2020, basophil count (trans-ancestry)", "GCST004631": "Astle 2016, basophil % of white cells",
    "GCST004618": "Astle 2016, basophil count", "GCST004634": "Astle 2016, basophil % of granulocytes",
    "GCST90013986": "Mbatchou 2021, basophil count", "GCST90473684": "UKB WGS 2025, allergic rhinitis (J30)",
    "GCST90038664": "D\u00f6nerta\u015f 2021, allergic rhinitis", "GCST90013970": "Mbatchou 2021, allergic rhinitis",
    "GCST90468131": "Loya 2025, hay fever", "GCST90309345": "Carey 2024, respiratory disease factor",
}


def fig8_table():
    c = pd.read_csv(REPO / "data/finemapping/iqgap1_open_targets_credible_sets.csv")
    g = c[(c.type == "gwas") & (c.study_n_indel_leads >= 1)].copy()  # studies that report an indel lead
    t = g.trait.str.lower()
    baso = g[t.str.contains("basophil") & ~t.str.contains("eosinophil")]
    # GCST90013920 is the Firth-corrected twin of GCST90013970; one of the two is shown
    allg = g[t.str.contains("rhinitis|hayfever|respiratory disease") & (g.study != "GCST90013920")]
    rows = []
    for group, part in [("Basophil traits (credible sets)", baso), ("Allergy traits (credible sets)", allg)]:
        for r in part.sort_values("pip_rs2074585", ascending=False).itertuples():
            rows.append((group, FIG8_LABELS[r.study], r.pip_rs2074585, r.pip_rs59240733))
    f = pd.read_csv(REPO / "data/biobank/iqgap1_finngen_two_variant.csv").set_index("phenocode")
    for code, name in [("H7_ALLERGICCONJUNCTIVITIS", "allergic conjunctivitis"), ("POLLENALLERG", "pollen allergy")]:
        p = float(f.loc[code, "PP_rs2074585"])
        rows.append(("Allergy traits (FinnGen, two variants)", "FinnGen release 12, " + name, p, 1 - p))
    return pd.DataFrame(rows, columns=["group", "label", "rs2074585", "rs59240733"])


def fig8():
    d = fig8_table()
    pos, labels, heads, y = [], [], [], 0.0
    for group in d.group.unique():
        if pos:
            y -= 0.6
        heads.append(len(pos)); pos.append(y); labels.append(group); y -= 1
        for _ in d[d.group == group].itertuples():
            pos.append(y); y -= 1
        labels += list(d[d.group == group].label)
    rowy = np.array([p for i, p in enumerate(pos) if i not in heads])
    fig, ax = plt.subplots(figsize=(7.05, 4.9), layout="constrained")
    ax.hlines(rowy, d[["rs2074585", "rs59240733"]].min(axis=1), d[["rs2074585", "rs59240733"]].max(axis=1), color=RULE, lw=1.1, zorder=1)
    h1, = ax.plot(d.rs2074585, rowy, "o", ms=6, color=BLUE, zorder=3, label="rs2074585 (splice-site variant)")
    h2, = ax.plot(d.rs59240733, rowy, "D", ms=5.2, mfc="white", mec=ORANGE, mew=1.3, zorder=4,
                  label="rs59240733 (ATTT insertion, 28 kb away)")
    ax.set_yticks(pos)
    ax.set_yticklabels(labels, fontsize=8)
    for i in heads:
        ax.get_yticklabels()[i].set_fontweight("bold")
        ax.get_yticklabels()[i].set_fontsize(9)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0.00", "0.25", "0.50", "0.75", "1.00"])
    ax.set_ylim(min(pos) - 0.9, max(pos) + 0.3)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Posterior probability that the variant is causal")
    fig.legend(handles=[h1, h2], loc="outside upper left", ncols=2, handletextpad=0.4, columnspacing=2.5)
    return fig


def main():
    set_style()
    out = REPO / "figures"
    out.mkdir(exist_ok=True)
    for name, draw in [("fig1_predicted_splice_variants.png", fig1), ("fig3_iqgap1_mechanism.png", fig3),
                       ("fig8_two_variant_finemapping.png", fig8)]:
        fig = draw()
        fig.savefig(out / name)
        plt.close(fig)
        print("wrote", out / name)


if __name__ == "__main__":
    main()
