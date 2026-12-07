"""Generate four publication-grade 300-DPI figures strictly from tracked aggregate CSVs.

Reads exclusively from versioned aggregate CSV files in BASE_DIR (never from raw local
API downloads or temporary artifacts). Derives all internal counts, denominators,
percentages, and annotations dynamically from the tracked CSVs; guarantees all source
fonts >= 8.0 pt on 10.4-inch canvases so final printed labels remain >= 5.6 pt at US
Letter full column width (~7.34 in). Uses Unicode minus (U+2212) and colorblind-safe
palettes.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# External non-pooled active-surveillance contextual benchmark (CANVAS network, all surveyed provinces, PMID 42048598)
CANVAS_OVERALL_COADMIN_PCT = 29.1
CANVAS_2_6M_COADMIN_PCT = 57.6

# Global publication styling (all text >= 8.0 pt on 10.4-in canvases -> >= 5.65 pt printed at 7.34 in)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8.6,
    "axes.titlesize": 9.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 8.1,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.unicode_minus": True,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "savefig.facecolor": "white",
})

# Colorblind-safe palette
C_NAVY = "#1b365d"
C_BLUE = "#2b6cb0"
C_TEAL = "#0d9488"
C_AMBER = "#d97706"
C_CORAL = "#c53030"
C_SLATE = "#64748b"
C_LIGHT_SLATE = "#cbd5e1"
C_PURPLE = "#6b46c1"
C_SKY = "#63b3ed"


def load_csv(name: str) -> list[dict[str, str]]:
    with (BASE_DIR / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def parse_ci(ci_str: str) -> tuple[float, float]:
    parts = ci_str.replace("–", "-").split("-")
    return (float(parts[0]), float(parts[1]))


def fmt_p_short(p_str: str) -> str:
    if p_str.startswith("<"):
        return "p < 10⁻³⁰⁰"
    val = float(p_str)
    if val >= 0.01:
        return f"p = {val:.2f}"
    if val >= 0.001:
        return f"p = {val:.3f}"
    exp = int(math.floor(math.log10(val)))
    mant = val / (10 ** exp)
    sup_map = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    return f"p = {mant:.1f}×10{str(exp).translate(sup_map)}"


def make_fig1() -> None:
    """Figure 1: Three-season quarterly trajectory, multi-tier age completeness, and ICH E2B units/strata."""
    q_rows = load_csv("faers_nirsevimab_quarterly_series.csv")
    age_rows = load_csv("faers_nirsevimab_age_completeness.csv")
    conc_rows = load_csv("faers_nirsevimab_age_concordance.csv")
    snap_rows = load_csv("faers_nirsevimab_snapshot_summary.csv")
    snap = {(r["section"], r["metric"]): r for r in snap_rows}
    row_lookup = {(r["dimension"], r["stratum"]): r for r in age_rows}

    n_total = int(snap[("snapshot_metadata", "total_unique_reports")]["value"])
    n_us_tot = int(row_lookup[("geography_psc", "US (primarysourcecountry=US)")]["n_reports"])
    n_nus_tot = int(row_lookup[("geography_psc", "Non-US (primarysourcecountry!=US)")]["n_reports"])
    n_post = int(snap[("historical_window_comparison", "post_2025_03_31_incremental_reports")]["value"])
    pct_post = float(snap[("historical_window_comparison", "post_2025_03_31_incremental_reports")]["pct"])
    max_adult_age = snap[("snapshot_metadata", "max_numeric_adult_age_years")]["value"]
    n_conc_tot = sum(int(r["n_reports"]) for r in conc_rows)
    n_conc_exact = sum(int(r["n_reports"]) for r in conc_rows if r["concordance_status"].startswith("Concordant"))

    fig = plt.figure(figsize=(10.4, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.32], width_ratios=[1.02, 1.06], hspace=0.46, wspace=0.72)

    # --- Panel A: Quarterly volume (US vs Non-US) + Numeric age completeness curve (0-100%) ---
    ax_a = fig.add_subplot(gs[0, :])
    qs = [r["year_quarter"] for r in q_rows]
    x = np.arange(len(qs))
    n_us = np.array([int(r["n_us"]) for r in q_rows])
    n_nus = np.array([int(r["n_nonus"]) for r in q_rows])
    pct_num = np.array([float(r["numeric_age_pct"]) for r in q_rows])
    pct_miss = np.array([float(r["completely_missing_pct"]) for r in q_rows])
    q2_idx = qs.index("2025Q2")
    q4_25_idx = qs.index("2025Q4")

    ax_a.bar(x, n_us, width=0.60, color=C_BLUE, label=f"US reports (n = {n_us_tot:,})")
    ax_a.bar(x, n_nus, width=0.60, bottom=n_us, color=C_TEAL, label=f"Non-US reports (n = {n_nus_tot:,})")

    for i, (u, nu) in enumerate(zip(n_us, n_nus)):
        tot = u + nu
        if i == q2_idx:
            ax_a.text(i, u + nu * 0.48, str(tot), ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")
        elif i == q4_25_idx:
            ax_a.text(i, tot - 22, str(tot), ha="center", va="top", fontsize=8.0, fontweight="bold", color="white")
        else:
            ax_a.text(i, tot + 8, str(tot), ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1e293b")

    ax_a.axvline(5.5, color=C_CORAL, linestyle="--", linewidth=1.2, zorder=4)
    ax_a.text(
        9.65, 468,
        f"Post–Mar 2025 expansion (+{n_post:,}; {pct_post:.1f}%)",
        color=C_CORAL, fontsize=8.0, fontweight="bold", va="top", ha="center",
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=C_CORAL, lw=0.75, alpha=0.96),
    )

    ax_a.set_ylim(0, 482)
    ax_a.set_yticks([0, 100, 200, 300, 400])
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(qs, fontsize=8.2)
    ax_a.set_ylabel("Quarterly Reports (n)", fontsize=8.6)
    ax_a.set_title(f"A. Three-Season OpenFDA FAERS Reporting Volume & Quarterly Age Completeness (N = {n_total:,})", loc="left", pad=22, fontsize=9.3)
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)

    ax_a2 = ax_a.twinx()
    ax_a2.spines["top"].set_visible(False)
    ax_a2.plot(x, pct_num, color=C_NAVY, marker="o", linewidth=1.8, markersize=4.6, label="Numeric age complete (%)", zorder=5)
    ax_a2.plot(x, pct_miss, color=C_AMBER, marker="s", linestyle="-.", linewidth=1.5, markersize=4.2, label="Completely missing age (%)", zorder=5)
    ax_a2.set_ylim(0, 100)
    ax_a2.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a2.set_ylabel("Age Completeness (%)", color=C_NAVY, fontsize=8.6)
    ax_a2.tick_params(axis="y", colors=C_NAVY, labelsize=8.2)

    # Dynamically derived 2025Q2 trough annotation placed cleanly in open whitespace
    q2_row = q_rows[q2_idx]
    q2_dev = int(q2_row["completely_missing_storage_dev_qual_n"])
    q2_cm = int(q2_row["completely_missing_n"])
    ax_a2.annotate(
        f"2025Q2 trough:\n{float(q2_row['numeric_age_pct']):.1f}% num., {float(q2_row['completely_missing_pct']):.1f}% miss.\n({q2_dev}/{q2_cm} stor./dev. PT)",
        xy=(q2_idx, pct_num[q2_idx] + 2.2),
        xytext=(6.25, 88.5),
        fontsize=8.0,
        color=C_NAVY,
        fontweight="bold",
        ha="center",
        va="center",
        multialignment="left",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec=C_AMBER, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_NAVY, lw=0.95, shrinkA=3, shrinkB=4),
        zorder=6,
    )

    h1, l1 = ax_a.get_legend_handles_labels()
    h2, l2 = ax_a2.get_legend_handles_labels()
    ax_a.legend(
        h1 + h2, l1 + l2,
        loc="lower center", bbox_to_anchor=(0.50, 1.01),
        ncol=4, frameon=False, fontsize=8.0, columnspacing=0.9, handletextpad=0.4,
    )

    # --- Panel B: Multi-tier age completeness across key reporting strata (0-100%) ---
    ax_b = fig.add_subplot(gs[1, 0])
    selected = [
        ("overall", "All FAERS reports mentioning nirsevimab", "All reports"),
        ("geography_psc", "US (primarysourcecountry=US)", "US (psc=US)"),
        ("geography_psc", "Non-US (primarysourcecountry!=US)", "Non-US"),
        ("us_expedite_code", "US: fulfillexpeditecriteria=3 (no companynumb)", "US: fe=3 (no co.#)"),
        ("us_expedite_code", "US: fulfillexpeditecriteria=2 (non-expedited)", "US: fe=2 (non-exp.)"),
        ("seriousness", "Serious (serious=1)", "Serious (code 1)"),
        ("seriousness", "Non-serious (serious=2)", "Non-serious (code 2)*"),
        ("report_category", "Reports with a selected error PT", "With error PT"),
        ("report_category", "Reports without a selected error PT", "Without error PT"),
        ("reporter_qualification", "Physician (1)", "Physician"),
        ("reporter_qualification", "Other HCP (3)", "Other HCP"),
        ("reporter_qualification", "Consumer/Non-HCP (5)", "Consumer"),
        ("rsv_season", "2023-2024", "Season 1 (2023–24)"),
        ("rsv_season", "2024-2025", "Season 2 (2024–25)"),
        ("rsv_season", "2025-2026", "Season 3 (2025–26)"),
    ]
    labels_b, p_num_b, p_ag_b, p_miss_b = [], [], [], []
    for dim, st, lbl in selected:
        r = row_lookup[(dim, st)]
        labels_b.append(f"{lbl} ({int(r['n_reports']):,})")
        p_num_b.append(float(r["numeric_age_pct"]))
        p_ag_b.append(float(r["agegroup_only_pct"]))
        p_miss_b.append(float(r["completely_missing_pct"]))

    y = np.arange(len(labels_b))[::-1]
    p_num_b = np.array(p_num_b)
    p_ag_b = np.array(p_ag_b)
    p_miss_b = np.array(p_miss_b)

    ax_b.barh(y, p_num_b, height=0.70, color=C_BLUE, label="Numeric + unit")
    ax_b.barh(y, p_ag_b, left=p_num_b, height=0.70, color=C_AMBER, label="Agegroup only")
    ax_b.barh(y, p_miss_b, left=p_num_b + p_ag_b, height=0.70, color=C_CORAL, label="Completely missing")

    for yi, pn, pa, pm in zip(y, p_num_b, p_ag_b, p_miss_b):
        ax_b.text(pn / 2.0, yi, f"{pn:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        if pm >= 15.0:
            ax_b.text(pn + pa + pm / 2.0, yi, f"{pm:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        elif pm >= 4.0:
            ax_b.text(101.8, yi, f"{pm:.1f}%", ha="left", va="center", color=C_CORAL, fontsize=8.0, fontweight="bold", clip_on=False)

    ax_b.set_xlim(0, 100)
    ax_b.set_xticks([0, 25, 50, 75, 100])
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(labels_b, fontsize=8.0)
    ax_b.set_xlabel("Percentage of Reports (0–100%)", fontsize=8.5)
    ax_b.set_title("B. Multi-Tier Age Completeness by Stratum", loc="left", pad=8, fontsize=9.2)
    ax_b.legend(loc="lower center", bbox_to_anchor=(0.48, -0.23), ncol=3, frameon=False, fontsize=8.0, columnspacing=0.8)

    # --- Panel C: Operational half-open numeric age strata & unit coding composition (all from CSVs) ---
    ax_c = fig.add_subplot(gs[1, 1])
    category_counts = {
        label.removeprefix("Agegroup-only: ").split(" (")[0]: int(row["n_reports"])
        for (dimension, label), row in row_lookup.items()
        if dimension == "agegroup_only_breakdown"
    }
    child_or_older = [name for name in category_counts if name not in ("Neonate", "Infant")]
    n_ag_12 = sum(category_counts.get(name, 0) for name in ("Neonate", "Infant"))
    n_ag_older = sum(category_counts[name] for name in child_or_older)
    n_cm_all = int(row_lookup[("overall", "All FAERS reports mentioning nirsevimab")]["completely_missing_n"])

    strata_items = [
        ("Neonates 0–27 d\n(ICH E11)", int(snap[("numeric_age_strata", "neonate_0_27d")]["value"]), C_TEAL),
        ("Infants 28 d–12 m\n(numeric)", int(snap[("numeric_age_strata", "infant_28d_12m")]["value"]), C_BLUE),
        (">12–24 m\n(numeric)", int(snap[("numeric_age_strata", "age_gt12m_24m")]["value"]), C_SKY),
        ("Age = 0 y\n(ambig. <1 y)", int(snap[("numeric_age_strata", "age_zero_years_ambiguous_lt1y")]["value"]), C_PURPLE),
        (">24 m–<18 y\n(age-at-event)", int(snap[("numeric_age_strata", "child_adolescent_gt24m_lt18y")]["value"]), "#e53e3e"),
        (f"≥18 y (to {max_adult_age} y)\n(age-at-event)", int(snap[("numeric_age_strata", "adult_ge18y")]["value"]), C_CORAL),
        ("Agegroup only:\nNeonate/Infant", n_ag_12, C_AMBER),
        ("Agegroup only:\n" + "/".join(child_or_older), n_ag_older, "#b45309"),
        ("Completely\nmissing age", n_cm_all, C_SLATE),
    ]
    for key, label in [
        ("age_zero_months_ambiguous_lt1m", "Age = 0 m"),
        ("age_zero_decades_ambiguous_lt10y", "Age = 0 decades"),
    ]:
        count = int(snap[("numeric_age_strata", key)]["value"])
        if count:
            strata_items.insert(4, (label, count, C_PURPLE))
    if sum(count for _, count, _ in strata_items) != n_total:
        raise ValueError("Figure 1C age strata must account for every report")
    yc = np.arange(len(strata_items))[::-1]
    vals_c = [it[1] for it in strata_items]
    pcts_c = [100.0 * v / n_total for v in vals_c]
    cols_c = [it[2] for it in strata_items]

    ax_c.barh(yc, pcts_c, height=0.66, color=cols_c, edgecolor="none")
    for yi, v, p in zip(yc, vals_c, pcts_c):
        ax_c.text(p + 1.2, yi, f"{v:,} ({p:.1f}%)", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#1e293b")

    ax_c.set_xlim(0, 82)
    ax_c.set_xticks([0, 20, 40, 60, 80])
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([it[0] for it in strata_items], fontsize=8.0)
    ax_c.set_xlabel(f"Share of All Reports (%, N = {n_total:,})", fontsize=8.5)
    ax_c.set_title("C. Age Strata, 0-Year & >24 m/Adult Flags", loc="left", pad=8, fontsize=9.2)
    ax_c.grid(axis="x", linestyle=":", alpha=0.45)

    # Derive ICH E2B unit breakdown dynamically from age_completeness.csv (zero hardcoded snapshot annotations)
    n_num_tot = int(row_lookup[("overall", "All FAERS reports mentioning nirsevimab")]["numeric_age_n"])
    units = sorted(
        ((int(row["n_reports"]), label) for (dimension, label), row in row_lookup.items()
         if dimension == "ich_e2b_age_unit"),
        reverse=True,
    )
    if sum(count for count, _ in units) != n_num_tot:
        raise ValueError("The age unit inset must account for every numeric age")
    unit_lines = [f"ICH E2B units (n = {n_num_tot:,}):"]
    for count, label in units:
        unit_lines.append(f"• {label}: {count:,} ({100 * count / n_num_tot:.1f}%)")
    u_note = "\n".join(unit_lines)
    ax_c.text(
        0.98, 0.37, u_note, transform=ax_c.transAxes,
        ha="right", va="center", multialignment="left", fontsize=8.0, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec="#94a3b8", lw=0.8),
    )

    n_unk_ser = int(snap[("seriousness_composition", "serious_unknown_missing")]["value"])
    fig.text(
        0.02, 0.012,
        f"*Unknown seriousness (n = {n_unk_ser}) preserved separately from Non-serious (code 2). "
        f"Dual-coded operational age concordance: {n_conc_exact:,}/{n_conc_tot:,} ({100.0 * n_conc_exact / n_conc_tot:.1f}%).",
        fontsize=8.0, color="#475569", ha="left",
    )

    fig.subplots_adjust(left=0.20, right=0.95, top=0.90, bottom=0.13)
    fig.savefig(FIG_DIR / "fig1_age_completeness_architecture.png", dpi=300)
    plt.close(fig)


def make_fig2() -> None:
    """Figure 2: US vs Non-US channel asymmetry, audited vaccine co-listing, and 5-category indication attribution."""
    chan_rows = load_csv("faers_nirsevimab_channel_architecture.csv")
    ind_rows = load_csv("faers_nirsevimab_indication_audit.csv")
    snap_rows = load_csv("faers_nirsevimab_snapshot_summary.csv")
    chan = {r["metric"]: r for r in chan_rows}
    snap = {(r["section"], r["metric"]): r for r in snap_rows}

    n_us = int(chan["Serious report (serious=1)"]["us_n"])
    n_nus = int(chan["Serious report (serious=1)"]["nonus_n"])
    n_tot = int(snap[("snapshot_metadata", "total_unique_reports")]["value"])
    n_ent = int(snap[("snapshot_metadata", "total_nirsevimab_drug_entries")]["value"])

    fig = plt.figure(figsize=(10.4, 7.8), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.96, 1.24], width_ratios=[1.28, 0.96], hspace=0.46, wspace=0.42)

    # --- Panel A: US vs Non-US regulatory & reporting-quality attributes (0-100%) ---
    ax_a = fig.add_subplot(gs[0, :])
    metrics_a = [
        ("Expedited flag (fulfillexpeditecriteria=1)", "Expedited\n(fe=1)"),
        ("Serious report (serious=1)", "Serious\n(code 1)"),
        ("Hospitalization outcome", "Hospital-\nization"),
        ("Composite RSV/LOE/LRTI marker present", "RSV/LOE/LRTI\nmarker+"),
        ("Reports with a selected error PT", "Selected\nerror PT"),
        ("Follow-up version >=2", "Follow-up\n≥v2"),
        ("Missing occurcountry field", "Missing\noccurcountry"),
        ("Completely missing age", "Completely\nmissing age"),
        ("Age-at-event >24m or Adult flag", "Age-at-event\n>24m/Adult"),
    ]
    x = np.arange(len(metrics_a))
    w = 0.38
    us_p, us_lo, us_hi = [], [], []
    nu_p, nu_lo, nu_hi = [], [], []
    for key, _ in metrics_a:
        r = chan[key]
        up = (100 * int(r["us_k"]) / int(r["us_n"])); ulo, uhi = parse_ci(r["us_ci95"])
        np_ = (100 * int(r["nonus_k"]) / int(r["nonus_n"])); nlo, nhi = parse_ci(r["nonus_ci95"])
        us_p.append(up); us_lo.append(up - ulo); us_hi.append(uhi - up)
        nu_p.append(np_); nu_lo.append(np_ - nlo); nu_hi.append(nhi - np_)

    ax_a.bar(x - w / 2, us_p, width=w, color=C_BLUE, yerr=[us_lo, us_hi], capsize=2.2, error_kw={"lw": 0.9, "ecolor": "#0f172a"}, label=f"US (primarysourcecountry = US; n = {n_us:,})")
    ax_a.bar(x + w / 2, nu_p, width=w, color=C_TEAL, yerr=[nu_lo, nu_hi], capsize=2.2, error_kw={"lw": 0.9, "ecolor": "#0f172a"}, label=f"Non-US (n = {n_nus:,})")

    for i in range(len(metrics_a)):
        if us_p[i] >= 84.0:
            ax_a.text(x[i] - w / 2, us_p[i] - 8.5, f"{us_p[i]:.1f}%", ha="center", va="top", fontsize=8.0, fontweight="bold", color="white")
        else:
            ax_a.text(x[i] - w / 2, min(98.5, us_p[i] + us_hi[i] + 2.0), f"{us_p[i]:.1f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_BLUE)
        if nu_p[i] >= 84.0:
            ax_a.text(x[i] + w / 2, nu_p[i] - 8.5, f"{nu_p[i]:.1f}%", ha="center", va="top", fontsize=8.0, fontweight="bold", color="white")
        else:
            ax_a.text(x[i] + w / 2, min(98.5, nu_p[i] + nu_hi[i] + 2.0), f"{nu_p[i]:.1f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_TEAL)

    ax_a.set_ylim(0, 100)
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([m[1] for m in metrics_a], fontsize=8.1)
    ax_a.set_ylabel("Reports (0–100%)", fontsize=8.5)
    ax_a.set_title("A. Structural Asymmetry Between US and Non-US FAERS Streams (95% Wilson CIs)", loc="left", pad=8, fontsize=9.3)
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)
    ax_a.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.1)

    # --- Panel B: Audited co-listed pediatric-eligible vaccine footprint & age-windowed comparison ---
    ax_b = fig.add_subplot(gs[1, 0])
    vax_strata = [
        ("Co-listed pediatric-eligible vaccine (all geographic reports; non-adult numerator)", "All geo. reports"),
        ("Co-listed pediatric-eligible vaccine | Reports without an adult flag (incl. unknown ages)", "Without adult flag"),
        ("Matching complete recorded start dates (pediatric vaccine; all geographic reports)", "Matching start dates"),
        ("Co-listed pediatric-eligible vaccine | Without a selected error PT, marker-absent (all)", "No error PT, m− (all)"),
        ("Co-listed pediatric-eligible vaccine | Without a selected error PT, marker-absent, 0-<2m (<60.875 d, excl 0y/0 decades)", "No error PT, m−, 0–<2 m"),
        ("Co-listed pediatric-eligible vaccine | Without a selected error PT, marker-absent, 2-6m (60.875-<213.0625 d)", "No error PT, m−, 2–6 m"),
        ("Co-listed pediatric-eligible vaccine | Reports with a selected error PT", "With error PT"),
        ("Co-listed adult/maternal RSV vaccine (Abrysvo/Arexvy/RSVpreF)", "Adult/mat. RSV vax*"),
    ]
    yb = np.arange(len(vax_strata))[::-1]
    h = 0.37
    u_vp, u_vlo, u_vhi, u_vk, u_vn = [], [], [], [], []
    n_vp, n_vlo, n_vhi, n_vk, n_vn = [], [], [], [], []
    for key, _ in vax_strata:
        r = chan[key]
        up = (100 * int(r["us_k"]) / int(r["us_n"])); ulo, uhi = parse_ci(r["us_ci95"])
        np_ = (100 * int(r["nonus_k"]) / int(r["nonus_n"])); nlo, nhi = parse_ci(r["nonus_ci95"])
        u_vp.append(up); u_vlo.append(up - ulo); u_vhi.append(uhi - up)
        u_vk.append(int(r["us_k"])); u_vn.append(int(r["us_n"]))
        n_vp.append(np_); n_vlo.append(np_ - nlo); n_vhi.append(nhi - np_)
        n_vk.append(int(r["nonus_k"])); n_vn.append(int(r["nonus_n"]))

    ax_b.barh(yb + h / 2, u_vp, height=h, color=C_BLUE, xerr=[u_vlo, u_vhi], capsize=2.0, error_kw={"lw": 0.8}, label="US FAERS", zorder=3)
    ax_b.barh(yb - h / 2, n_vp, height=h, color=C_TEAL, xerr=[n_vlo, n_vhi], capsize=2.0, error_kw={"lw": 0.8}, label="Non-US FAERS", zorder=3)

    for i, yi in enumerate(yb):
        ax_b.text(
            u_vp[i] + u_vhi[i] + 1.0, yi + h / 2, f"{u_vp[i]:.1f}% ({u_vk[i]:,}/{u_vn[i]:,})",
            va="center", ha="left", fontsize=8.0, color=C_BLUE, fontweight="bold",
            bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.88), zorder=5,
        )
        ax_b.text(
            n_vp[i] + n_vhi[i] + 1.0, yi - h / 2, f"{n_vp[i]:.1f}% ({n_vk[i]:,}/{n_vn[i]:,})",
            va="center", ha="left", fontsize=8.0, color=C_TEAL, fontweight="bold",
            bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.88), zorder=5,
        )

    ax_b.axvline(CANVAS_OVERALL_COADMIN_PCT, color=C_AMBER, linestyle="--", linewidth=1.15, zorder=1)
    ax_b.annotate(
        f"CANVAS (all prov.):\n{CANVAS_OVERALL_COADMIN_PCT:.1f}% overall\n{CANVAS_2_6M_COADMIN_PCT:.1f}% at 2–6 m\n(non-pooled)",
        xy=(CANVAS_OVERALL_COADMIN_PCT + 0.4, 5.5),
        xytext=(41.5, 6.45),
        color="#b45309", fontsize=8.0, fontweight="bold", va="center", ha="left", multialignment="left",
        bbox=dict(boxstyle="round,pad=0.24", fc="#fffbeb", ec=C_AMBER, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=1.0, shrinkA=2, shrinkB=2),
        zorder=6,
    )

    ax_b.set_xlim(0, 74)
    ax_b.set_xticks([0, 20, 40, 60])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([s[1] for s in vax_strata], fontsize=8.0)
    ax_b.set_xlabel("Reports with Co-Listed Vaccine (%)", fontsize=8.5)
    ax_b.set_title("B. Audited Co-Listed Vaccine Footprint", loc="left", pad=8, fontsize=9.2)
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)

    # --- Panel C: Drug-entry vs 5-category hierarchical report-level indication attribution (0-100%) ---
    ax_c = fig.add_subplot(gs[1, 1])
    ind_map = {(r["level"], r["geography"], r["category"]): r for r in ind_rows}

    n_ent_us = int(ind_map[("drug_entry_nirsevimab", "US", "prophylaxis_immunisation")]["denominator"])
    n_ent_nus = int(ind_map[("drug_entry_nirsevimab", "Non-US", "prophylaxis_immunisation")]["denominator"])

    bars_c = [
        (f"Drug-entry\nAll ({n_ent:,})", "drug_entry_nirsevimab", "All"),
        (f"Drug-entry\nUS ({n_ent_us:,})", "drug_entry_nirsevimab", "US"),
        (f"Drug-entry\nNon-US ({n_ent_nus:,})", "drug_entry_nirsevimab", "Non-US"),
        (f"Report via\nnirsevimab† ({n_tot:,})", "report_hier_via_nirsevimab_entry", "All"),
        (f"Report via\nany drug† ({n_tot:,})", "report_hier_via_any_drug_entry", "All"),
    ]
    yc = np.arange(len(bars_c))[::-1]
    cats = [
        ("prophylaxis_immunisation", "Prophylaxis / immun.", C_TEAL),
        ("target_disease_coded", "Target disease (RSV)", C_PURPLE),
        ("other_specified", "Other specified", C_SKY),
        ("explicit_unknown", "Explicit unknown", C_AMBER),
        ("blank_missing", "Blank / missing", C_LIGHT_SLATE),
    ]
    lefts = np.zeros(len(bars_c))
    for c_key, c_lbl, c_col in cats:
        rows = [ind_map[(lvl, geo, c_key)] for _, lvl, geo in bars_c]
        vals = np.array([100 * int(row["count"]) / int(row["denominator"]) for row in rows])
        ax_c.barh(yc, vals, left=lefts, height=0.58, color=c_col, label=c_lbl)
        for j, (v, lf) in enumerate(zip(vals, lefts)):
            if v >= 14.0:
                tc = "white" if c_col in (C_TEAL, C_PURPLE) else "#1e293b"
                ax_c.text(lf + v / 2.0, yc[j], f"{v:.1f}%", ha="center", va="center", fontsize=8.0, fontweight="bold", color=tc)
        lefts += vals

    ax_c.axhline(yc[2] - 0.5, color="#94a3b8", linestyle=":", linewidth=0.95)
    ax_c.set_xlim(0, 100)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([b[0] for b in bars_c], fontsize=8.0)
    ax_c.set_xlabel("Share of Entries or Reports (0–100%)", fontsize=8.5)
    ax_c.set_title("C. Drug-Entry vs. Report Indications", loc="left", pad=8, fontsize=9.2)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.44, -0.21), ncol=2, frameon=False, fontsize=8.0, columnspacing=0.8)

    fig.text(
        0.02, 0.010,
        "*Abrysvo, Arexvy, or RSVpreF (HBIG, HD Fluzone/Shingrix, and adult-flagged reports excluded from pediatric numerator).\n"
        "†Report-level precedence: prophylaxis > target disease > other specified > explicit unknown > blank.",
        fontsize=8.0, color="#475569", ha="left", va="bottom",
    )

    fig.subplots_adjust(left=0.19, right=0.96, top=0.92, bottom=0.22)
    fig.savefig(FIG_DIR / "fig2_us_nonus_channel_split.png", dpi=300)
    plt.close(fig)


def make_fig3() -> None:
    """Figure 3: Pure-PT marker decomposition and hierarchical hypersensitivity ascertainment with constant-endpoint geography."""
    hyp_rows = load_csv("faers_nirsevimab_hypersensitivity_ascertainment.csv")
    chan_rows = load_csv("faers_nirsevimab_channel_architecture.csv")
    hmap = {r["endpoint_code"]: r for r in hyp_rows}
    chan = {r["metric"]: r for r in chan_rows}

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.4, 5.8), dpi=300, gridspec_kw={"width_ratios": [1.04, 1.18], "wspace": 0.48})

    # --- Panel A: Pure Single MedDRA PTs — Decomposed Marker-Absent vs RSV-Specific vs LOE/Nonspec LRTI (0-100%) ---
    pure_codes = [
        ("PT_WHEEZING", "Wheezing (non-label)"),
        ("PT_DYSPNOEA", "Dyspnoea (Sec 5.1)"),
        ("PT_NEONATAL_DYSPNOEA", "Neonatal dyspnoea"),
        ("PT_CYANOSIS", "Cyanosis (Sec 5.1)"),
        ("PT_APNOEA", "Apnoea (non-label)"),
        ("PT_HYPOTONIA", "Hypotonia (Sec 5.1)"),
        ("PT_URTICARIA", "Urticaria (Sec 5.1)"),
        ("PT_RASH", "Rash (Sec 6.1 Table 3)"),
        ("PT_HYPERSENSITIVITY", "Hypersensitivity"),
        ("PT_ANGIOEDEMA", "Angioedema"),
        ("PT_HHE", "HHE (exploratory)"),
        ("PT_HYPOTONIA_NEONATAL", "Hypotonia neonatal"),
        ("PT_CYANOSIS_NEONATAL", "Cyanosis neonatal"),
        ("PT_ANAPHYLACTIC_REACTION", "Anaphylactic reaction"),
        ("PT_DRUG_HYPERSENSITIVITY", "Drug hypersensitivity"),
    ]
    ya = np.arange(len(pure_codes))[::-1]
    abs_pcts, rsv_pcts, loe_lrti_pcts, ns, pos_ns = [], [], [], [], []
    for code, _ in pure_codes:
        r = hmap[code]
        n = int(r["n_unique_reports"])
        n_abs = int(r["composite_marker_absent_n"])
        n_rsv = int(r["rsv_specific_n"])
        n_other_m = int(r["loe_only_no_rsv_n"]) + int(r["nonspec_lrti_only_n"])
        abs_pcts.append(100.0 * n_abs / n if n else 0.0)
        rsv_pcts.append(100.0 * n_rsv / n if n else 0.0)
        loe_lrti_pcts.append(100.0 * n_other_m / n if n else 0.0)
        ns.append(n)
        pos_ns.append(int(r["composite_marker_present_n"]))

    abs_pcts = np.array(abs_pcts)
    rsv_pcts = np.array(rsv_pcts)
    loe_lrti_pcts = np.array(loe_lrti_pcts)

    ax_a.barh(ya, abs_pcts, height=0.68, color=C_TEAL, label="Marker absent")
    ax_a.barh(ya, rsv_pcts, left=abs_pcts, height=0.68, color=C_CORAL, label="RSV-specific PT")
    ax_a.barh(ya, loe_lrti_pcts, left=abs_pcts + rsv_pcts, height=0.68, color=C_AMBER, label="LOE / LRTI only")

    for yi, ap, rp, lp, n, pn in zip(ya, abs_pcts, rsv_pcts, loe_lrti_pcts, ns, pos_ns):
        if rp >= 22.0:
            ax_a.text(ap + rp / 2.0, yi, f"{rp:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        if pn == 0:
            ax_a.text(50.0, yi, f"0.0% m+ (n={n})", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        else:
            ax_a.text(102.0, yi, f"{pn}/{n}", ha="left", va="center", color="#1e293b", fontsize=8.0, fontweight="bold", clip_on=False)

    ax_a.set_xlim(0, 100)
    ax_a.set_xticks([0, 25, 50, 75, 100])
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([lbl for _, lbl in pure_codes], fontsize=8.0)
    ax_a.set_xlabel("Share of Unique Reports (0–100%)", fontsize=8.5)
    ax_a.set_title("A. Marker Co-Reporting by Pure PT", loc="left", pad=8, fontsize=9.2)
    ax_a.legend(loc="lower center", bbox_to_anchor=(0.48, -0.22), ncol=3, frameon=False, fontsize=8.0, columnspacing=0.6)

    # --- Panel B: Hierarchical Composite Ascertainment Tiers ---
    tiers_b = [
        ("TIER1_EXPLICIT_ANAPH_HYP", "Tier 1: Explicit\nAnaph./Hypersens."),
        ("TIER2_STRICT_IMMUNOLOGIC", "Tier 2: Strict\nImmunologic"),
        ("TIER3A_SEC51_VERBATIM", "Tier 3A: Sec 5.1\nVerbatim (4 PTs)"),
        ("TIER3B_SEC51_PLUS_TIER1", "Tier 3B: Sec 5.1\n+ Tier 1"),
        ("TIER3C_SEC51_NEONATAL_EXP", "Tier 3C: Sec 5.1 +\nTier 1 + Neo./HHE"),
        ("TIER3_NEONATAL_EXT_ONLY", "Neonatal/HHE\nExtension ONLY*"),
        ("TIER4_SEC61_GROUPED_RASH", "Tier 4: Sec 6.1\nGrouped Rash"),
        ("REF_SEC61_GROUPED_ISR", "Ref: Sec 6.1\nInj. Site Reaction"),
    ]
    yb = np.arange(len(tiers_b))[::-1]
    t_abs = np.array([int(hmap[c]["composite_marker_absent_n"]) for c, _ in tiers_b])
    t_pos = np.array([int(hmap[c]["composite_marker_present_n"]) for c, _ in tiers_b])
    t_tot = t_abs + t_pos

    ax_b.barh(yb, t_abs, height=0.62, color=C_BLUE, label="Marker-absent IDs")
    ax_b.barh(yb, t_pos, left=t_abs, height=0.62, color=C_CORAL, hatch="///", edgecolor="white", linewidth=0.4, label="Composite marker+")

    for yi, ta, tp, tt in zip(yb, t_abs, t_pos, t_tot):
        if tp > 0:
            ax_b.text(tt + 3.0, yi, f"{tt} ({ta} m−; {100.0 * tp / tt:.1f}%)", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#1e293b")
        else:
            ax_b.text(tt + 3.0, yi, f"{tt} (0% m+)", va="center", ha="left", fontsize=8.0, fontweight="bold", color=C_NAVY)

    ax_b.set_xlim(0, 260)
    ax_b.set_xticks([0, 50, 100, 150, 200, 250])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([lbl for _, lbl in tiers_b], fontsize=8.0)
    ax_b.set_xlabel("Unique FAERS Report IDs (n)", fontsize=8.5)
    ax_b.set_title("B. Composite Tiers & Neonatal/HHE Extension", loc="left", pad=8, fontsize=9.2)
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b.legend(loc="lower center", bbox_to_anchor=(0.48, -0.22), ncol=2, frameon=False, fontsize=8.0)

    # Dynamically derived constant-endpoint Tier 3B geographic contrast summary box
    r_all = chan["Tier 3B: FDA Sec 5.1 + Tier 1 | All reports (unfiltered)"]
    r_jnt = chan["Tier 3B: FDA Sec 5.1 + Tier 1 | Marker-absent numerator / all reports"]
    r_mng = chan["Tier 3B: FDA Sec 5.1 + Tier 1 | Among marker-absent reports"]
    r_clm = chan["Tier 3B: FDA Sec 5.1 + Tier 1 | Among marker- and error-PT-absent reports"]

    geo_box = (
        "Tier 3B (US vs. Non-US, nominal):\n"
        f"• All: {float(r_all['us_pct']):.1f}% vs {float(r_all['nonus_pct']):.1f}% ({fmt_p_short(r_all['nominal_fisher_p_two_sided'])})\n"
        f"• Joint: {float(r_jnt['us_pct']):.1f}% vs {float(r_jnt['nonus_pct']):.1f}% ({fmt_p_short(r_jnt['nominal_fisher_p_two_sided'])})\n"
        f"• m−: {float(r_mng['us_pct']):.1f}% vs {float(r_mng['nonus_pct']):.1f}% ({fmt_p_short(r_mng['nominal_fisher_p_two_sided'])})\n"
        f"• No-err, m−: {float(r_clm['us_pct']):.1f}% vs {float(r_clm['nonus_pct']):.1f}% ({fmt_p_short(r_clm['nominal_fisher_p_two_sided'])})"
    )
    ax_b.text(
        0.99, 0.03, geo_box,
        transform=ax_b.transAxes, ha="right", va="bottom", multialignment="left", fontsize=8.0, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=C_CORAL, lw=0.8),
    )

    neo_row = hmap["TIER3_NEONATAL_EXT_ONLY"]
    nq_row = hmap["TIER3_NEONATAL_QUAL_ONLY"]
    hhe_row = hmap["TIER3_EXPLORATORY_HHE_ONLY"]
    fig.text(
        0.02, 0.010,
        f"*Neonatal/HHE Extension ONLY: {neo_row['n_unique_reports']} additional report IDs ({nq_row['n_unique_reports']} neonatal-qualified + "
        f"{hhe_row['n_unique_reports']} exploratory HHE-qualifying; {neo_row['unique_reg_id_clusters_n']} reg-ID clusters; "
        f"{neo_row['spontaneous_rt1_n']} spontaneous [{nq_row['spontaneous_rt1_n']}+{hhe_row['spontaneous_rt1_n']}]).",
        fontsize=8.0, color="#475569", ha="left",
    )

    fig.subplots_adjust(left=0.19, right=0.97, top=0.91, bottom=0.21)
    fig.savefig(FIG_DIR / "fig3_hypersensitivity_ascertainment.png", dpi=300)
    plt.close(fig)


def make_fig4() -> None:
    """Figure 4: Nested progressive + sensitivity cohort-filter retention heatmap, case versions, and duration forensics."""
    hyp_rows = load_csv("faers_nirsevimab_hypersensitivity_ascertainment.csv")
    snap_rows = load_csv("faers_nirsevimab_snapshot_summary.csv")
    hmap = {r["endpoint_code"]: r for r in hyp_rows}
    snap = {(r["section"], r["metric"]): r for r in snap_rows}

    n_total = int(snap[("snapshot_metadata", "total_unique_reports")]["value"])
    n_spont = int(snap[("analytic_cohort_denominators", "cohort_spontaneous_only_rt1")]["value"])
    n_susp = int(snap[("analytic_cohort_denominators", "cohort_suspect_only")]["value"])
    n_srec = int(snap[("analytic_cohort_denominators", "cohort_suspect_and_recovered_pediatric_le24m")]["value"])
    n_snum = int(snap[("analytic_cohort_denominators", "cohort_suspect_and_numeric_le24m")]["value"])
    n_spos = int(snap[("analytic_cohort_denominators", "cohort_strict_pos_numeric_suspect_le24m")]["value"])
    n_tw = int(snap[("analytic_cohort_denominators", "cohort_touffaha_window_suspect_num_le24m")]["value"])

    fig = plt.figure(figsize=(10.4, 6.2), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.34, 1.00], wspace=0.48)

    # --- Panel A: Strictly Nested Progressive Filters (Cols 1-4) + Sensitivity Cohorts (Cols 5-6) ---
    ax_a = fig.add_subplot(gs[0, 0])
    endpoint_codes = [
        ("ALL_COHORT", f"All reports ({n_total:,})"),
        ("TIER1_EXPLICIT_ANAPH_HYP", "Tier 1: Anaph./Hyp."),
        ("TIER2_STRICT_IMMUNOLOGIC", "Tier 2: Strict Imm."),
        ("TIER3B_SEC51_PLUS_TIER1", "Tier 3B: Sec 5.1+T1"),
        ("TIER3_NEONATAL_EXT_ONLY", "Neonatal/HHE ONLY"),
        ("PT_CYANOSIS", "PT: Cyanosis"),
        ("PT_HYPOTONIA", "PT: Hypotonia"),
        ("TIER4_SEC61_GROUPED_RASH", "Tier 4: Grouped Rash"),
        ("REF_SEC61_GROUPED_ISR", "Ref: Inj. Site React."),
        ("REF_APNOEA_CLUSTER", "Ref: Apnoea/Inf."),
    ]
    endpoints = []
    for code, base_lbl in endpoint_codes:
        if code == "ALL_COHORT":
            endpoints.append((code, base_lbl))
        else:
            endpoints.append((code, f"{base_lbl} ({int(hmap[code]['n_unique_reports']):,})"))

    col_labels = [
        f"1. Susp.\n({n_susp:,})",
        f"2. Recov.*\n({n_srec:,})",
        f"3. Num.\n({n_snum:,})",
        f"4. >0–24m\n({n_spos:,})",
        f"Spont.\n({n_spont:,})",
        f"≤Mar25†\n({n_tw:,})",
    ]

    mat = np.zeros((len(endpoints), 6))
    annot = []
    for i, (code, _) in enumerate(endpoints):
        if code == "ALL_COHORT":
            tot = n_total
            cnts = [n_susp, n_srec, n_snum, n_spos, n_spont, n_tw]
        else:
            r = hmap[code]
            tot = int(r["n_unique_reports"])
            cnts = [
                int(r["retained_suspect_only_n"]),
                int(r["retained_suspect_rec_ped24m_n"]),
                int(r["retained_suspect_num_le24m_n"]),
                int(r["retained_strict_pos_num_susp_n"]),
                int(r["spontaneous_rt1_n"]),
                int(r["retained_retro_init_le202503_n"]),
            ]
        row_a = []
        for j, c in enumerate(cnts):
            pct = 100.0 * c / tot if tot else 0.0
            mat[i, j] = pct
            row_a.append(f"{pct:.0f}%\n({c:,})" if pct == 100.0 else f"{pct:.1f}%\n({c:,})")
        annot.append(row_a)

    im = ax_a.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
    for i in range(len(endpoints)):
        for j in range(6):
            val = mat[i, j]
            tc = "white" if val >= 62.0 else "#0f172a"
            ax_a.text(j, i, annot[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color=tc)

    ax_a.axvline(3.5, color="white", linewidth=2.2)

    ax_a.set_xticks(np.arange(6))
    ax_a.set_xticklabels(col_labels, fontsize=8.0)
    ax_a.set_yticks(np.arange(len(endpoints)))
    ax_a.set_yticklabels([lbl for _, lbl in endpoints], fontsize=8.0)
    ax_a.set_title("A. Nested Filters (1–4) & Sensitivity Cohorts (%)", loc="left", pad=8, fontsize=9.2)
    cbar = fig.colorbar(im, ax=ax_a, fraction=0.036, pad=0.025)
    cbar.set_label("Retained (%)", fontsize=8.2)
    cbar.ax.tick_params(labelsize=8.0)
    cbar.set_ticks([0, 25, 50, 75, 100])

    # --- Panel B & C: Case-Version Progression (v1-v7) & Administrative Duration Forensics ---
    gs_r = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.05], hspace=0.52)

    ax_b1 = fig.add_subplot(gs_r[0])
    vers = [f"v{k}" for k in range(1, 8)]
    vcnts = [int(snap[("case_version_handling", f"safetyreportversion_v{k}")]["value"]) for k in range(1, 8)]
    vpcts = [100.0 * c / n_total for c in vcnts]
    xv = np.arange(len(vers))
    bar_cols = [C_BLUE] + [C_TEAL] * 6
    ax_b1.bar(xv, vpcts, width=0.62, color=bar_cols)
    for i, (c, p) in enumerate(zip(vcnts, vpcts)):
        if i <= 2:
            ax_b1.text(i, p + 2.0, f"{c:,}\n({p:.1f}%)", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1e293b")
        else:
            ax_b1.text(i, p + 2.0, f"{c:,}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1e293b")
    ax_b1.set_ylim(0, 86)
    ax_b1.set_yticks([0, 25, 50, 75])
    ax_b1.set_xticks(xv)
    ax_b1.set_xticklabels(vers, fontsize=8.2)
    ax_b1.set_ylabel("Reports (%)", fontsize=8.4)
    n_fup = int(snap[("case_version_handling", "followup_versions_v2_plus")]["value"])
    p_fup = float(snap[("case_version_handling", "followup_versions_v2_plus")]["pct"])
    ax_b1.set_title(f"B. Case Versions ({p_fup:.1f}% Follow-Up v2–v7)", loc="left", pad=6, fontsize=9.1)
    ax_b1.grid(axis="y", linestyle=":", alpha=0.45)

    n_ex_dup = int(snap[("case_version_handling", "exact_signature_near_duplicate_excess_reports")]["value"])
    p_ex_dup = float(snap[("case_version_handling", "exact_signature_near_duplicate_excess_reports")]["pct"])
    n_rg_dup = int(snap[("case_version_handling", "informative_reg_id_excess_reports")]["value"])
    p_rg_dup = float(snap[("case_version_handling", "informative_reg_id_excess_reports")]["pct"])
    n_cb_dup = int(snap[("case_version_handling", "combined_exact_or_reg_id_excess_reports")]["value"])
    p_cb_dup = float(snap[("case_version_handling", "combined_exact_or_reg_id_excess_reports")]["pct"])

    ax_b1.text(
        0.99, 0.96,
        f"Spont. (rt=1): {n_spont:,}\n"
        f"Exact-sig excess: {n_ex_dup} ({p_ex_dup:.1f}%)\n"
        f"Reg-ID excess: {n_rg_dup} ({p_rg_dup:.1f}%)\n"
        f"Combined: {n_cb_dup} ({p_cb_dup:.1f}%)",
        transform=ax_b1.transAxes, ha="right", va="top", multialignment="left", fontsize=8.0, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.24", fc="#f8fafc", ec="#94a3b8", lw=0.8),
    )

    ax_b2 = fig.add_subplot(gs_r[1])

    def dated_from_note(note: str) -> str:
        if "n = " in note:
            return note.split("n = ")[1].split(" with")[0]
        return ""

    s_stop_n = dated_from_note(snap[("duration_reporting", "median_start_to_stop_days")]["note"]).split("/")[0]
    s_init_n = dated_from_note(snap[("duration_reporting", "median_start_to_initial_receive_days")]["note"]).split("/")[0]
    s_lat_n = dated_from_note(snap[("duration_reporting", "median_start_to_latest_receipt_days")]["note"]).split("/")[0]

    t1_r = hmap["TIER1_EXPLICIT_ANAPH_HYP"]
    t2_r = hmap["TIER2_STRICT_IMMUNOLOGIC"]
    t3b_r = hmap["TIER3B_SEC51_PLUS_TIER1"]

    dur_items = [
        (f"Start–Stop\n(interval; n={int(s_stop_n):,})", float(snap[("duration_reporting", "median_start_to_stop_days")]["value"]), C_SLATE),
        (f"Tier 1 m−\n(n={t1_r['marker_absent_dated_n']}/{t1_r['composite_marker_absent_n']})", float(t1_r["marker_absent_median_start_to_init_days"]), C_CORAL),
        (f"Tier 2 m−\n(n={t2_r['marker_absent_dated_n']}/{t2_r['composite_marker_absent_n']})", float(t2_r["marker_absent_median_start_to_init_days"]), C_AMBER),
        (f"Tier 3B m−\n(n={t3b_r['marker_absent_dated_n']}/{t3b_r['composite_marker_absent_n']})", float(t3b_r["marker_absent_median_start_to_init_days"]), C_TEAL),
        (f"All Init. Recv\n(n={int(s_init_n):,})", float(snap[("duration_reporting", "median_start_to_initial_receive_days")]["value"]), C_BLUE),
        (f"All Latest Rcpt\n(n={int(s_lat_n):,})", float(snap[("duration_reporting", "median_start_to_latest_receipt_days")]["value"]), C_NAVY),
    ]
    yd = np.arange(len(dur_items))[::-1]
    dvals = [it[1] for it in dur_items]
    dcols = [it[2] for it in dur_items]
    ax_b2.barh(yd, dvals, height=0.60, color=dcols)
    for yi, dv in zip(yd, dvals):
        ax_b2.text(dv + 2.8, yi, f"{dv:.1f} d", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#1e293b")
    ax_b2.set_xlim(0, 152)
    ax_b2.set_xticks([0, 50, 100, 150])
    ax_b2.set_yticks(yd)
    ax_b2.set_yticklabels([it[0] for it in dur_items], fontsize=8.0)
    ax_b2.set_xlabel("Median Recorded Interval / Lag (Days)", fontsize=8.3)
    ax_b2.set_title("C. Start-to-Stop & Receipt Lag (Not Onset)", loc="left", pad=6, fontsize=9.1)
    ax_b2.grid(axis="x", linestyle=":", alpha=0.45)

    n_tw_upd = int(snap[("historical_window_comparison", "received_through_2025_03_31_suspect_num_le24m_post_mar2025_receipt")]["value"])
    n_pos_stop = int(snap[("duration_reporting", "start_to_stop_positive_intervals_n")]["value"])
    fig.text(
        0.02, 0.010,
        f"*Suspect + numeric ≤24 m (incl. 0 y) or agegroup-only 1/2. †Retrospective initial-receipt ≤2025-03-31 ({n_tw_upd}/{n_tw:,} updated later). "
        f"Start–stop: {n_pos_stop}/{int(s_stop_n):,} positive.",
        fontsize=8.0, color="#475569", ha="left",
    )

    fig.subplots_adjust(left=0.17, right=0.97, top=0.91, bottom=0.14)
    fig.savefig(FIG_DIR / "fig4_sensitivity_cohort_filtering.png", dpi=300)
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    for p in sorted(FIG_DIR.glob("*.png")):
        print(f"GENERATED {p.name}: {p.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
