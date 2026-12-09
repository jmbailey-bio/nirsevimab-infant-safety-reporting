# Age Completeness, Regulatory Channel Asymmetry, and Label-Anchored Hypersensitivity Ascertainment in FAERS Reports Mentioning Nirsevimab (2023–2026)

Not yet passed internal AI review.

**Author:** Jacob M. Bailey (`Independent Researcher`; ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))
**DOI:** `10.5281/zenodo.24918482` | **License:** MIT

## Overview

Reproducible, strictly descriptive clinical pharmacovigilance reporting-quality audit of all OpenFDA FAERS reports mentioning **nirsevimab / Beyfortus** (`last_updated: 2026-10-28`, `receivedate: 2023-10-03` to `2026-09-30`, `N = 1,805` unique `safetyreportid` records across `2,002` nirsevimab drug entries: `1,767` spontaneous [`reporttype = 1`], `36` study [`reporttype = 2`], `2` other [`reporttype = 3`]) anchored to single-field verbatim excerpts across ten audited entries of the November 23, 2026 US FDA Prescribing Information (`set_id: 2f08fa60-f674-432d-801b-1f9514bd9b39`, version `35`, BLA `761328`).

**Scope Boundaries:**
- Strictly descriptive clinical reporting-quality audit only.
- Does **not** pool distinct reporting systems (FAERS vs. VAERS, EudraVigilance, or active surveillance networks).
- Does **not** infer clinical incidence, comparative risk, causality, or treatment/prescribing guidance.

## Key Empirical Findings

1. **Three-Season Expansion, Multi-Tier Age Completeness, and Operational Concordance:** Over half (`954/1,805`, `52.85%`) of reports had initial receive dates after March 2025 (and `221/667` [`33.13%`] of the retrospective initial-receipt `≤2025-03-31` filtered subset received updates later). Across all `1,805` unique report IDs, `1,394` (`77.23%`) supplied numeric age across five ICH E2B units, `218` (`12.08%`) supplied `patientagegroup` only (`187` coded neonates/infants), and `193` (`10.69%`) lacked age completely (`76/193` [`39.38%`] carrying storage/syringe/device/quality PTs; `2025Q2` trough `49.53%` numeric, `35.51%` [`38/107`] completely missing, `30/38` with storage/syringe/device/quality PTs including `14` consumer `Syringe issue` reports across EU `9`, CN `2`, CA/CH/US `1` each). Explicit six-unit operational age mapping achieved `599/599` (`100.00%`) exact concordance among dual-coded reports. Sixty-six reports (`62` US; numeric adults up to `91` years) carried age-at-event `>24`-month/adult flags (`57/66` overall and `54/62` US with a selected error PT).
2. **US vs. Non-US Literal Regulatory Fields & Audited Vaccine Co-Listing:** Non-US reports (`n = 1,030`; top `primarysourcecountry` values: literal `EU 541`, `FR 176`, `JP 75`, `ES 56`) were `97.18%` `fulfillexpeditecriteria = 1` (`1,001/1,030`), `97.09%` serious (`1,000/1,030`; `1` unknown-seriousness report `25416390` preserved separately), and `67.57%` composite RSV/LOE/LRTI marker-present (`696/1,030`), whereas US reports (`n = 775`) were `5.03%` `fe = 1` (`39/775`), `43.74%` literal `fe = 3` (lacking `companynumb` and `occurcountry`), `19.48%` serious (`151/775`), and `69.29%` reports with a selected error PT (`537/775`). Audited pediatric-eligible active vaccines (excluding passive HBIG, adult-only High-Dose Fluzone/Shingrix, and adult-flagged reports from the numerator) were co-listed in `94/775` (`12.13%`) all US reports (`94/721` [`13.04%`] without an adult flag; `13/94` with matching complete recorded start dates) and `71/1,030` (`6.89%`) all Non-US reports (`71/1,027` [`6.91%`] without an adult flag; `16/71` matching start dates); among marker-absent reports without a selected error PT aged `2–6` months, co-listing was `7/50` (`14.00%`) US vs. `21/72` (`29.17%`) Non-US (sample OR `0.395`, nominal two-sided Fisher *p* = `0.079`).
3. **Label-Anchored Hypersensitivity Ascertainment, Denominator Choice, and Linked-Cluster Sensitivity:** Composite marker-positive reports (`732/1,805`) comprised `609` RSV-specific, `81` LOE-without-RSV, and `42` nonspecific-LRTI-only reports. Explicit anaphylaxis/hypersensitivity (`Tier 1`, `n = 5`, `1/5` co-listing a pediatric COVID-19 vaccine) and strict immunologic terms (Tier 2, 37 report IDs in 36 regulatory-ID clusters) were `0.00%` marker-present, whereas pediatric FDA Section 5.1 verbatim manifestations (`Tier 3A`, `n = 101`) were `37.62%` (`38/101`) marker-present, driven by `Dyspnoea` (`30/46` [`65.22%`] RSV-specific; nonoverlapping composite comparison `35/46` [`76.09%`] vs. `0/27` [`0.00%`] `Urticaria`, nominal *p* = `1.64 × 10⁻¹¹`; disjoint comparison excluding overlapping report `24451668` from both arms: `35/45` [`77.78%`] vs. `0/36` [`0.00%`] `Tier 2`, nominal *p* = `3.96 × 10⁻¹⁴`). Holding `Tier 3B` constant, US vs. Non-US shares depended on denominator: `25/775` (`3.23%`) vs. `80/1,030` (`7.77%`) unfiltered (nominal *p* = `3.96 × 10⁻⁵`), `25/775` (`3.23%`) vs. `42/1,030` (`4.08%`) joint (*p* = `0.380`), `25/739` (`3.38%`) vs. `42/334` (`12.57%`) among marker-absent reports (sample OR `0.243`, nominal *p* = `4.01 × 10⁻⁸`; regulatory-ID clusters `25/736` vs. `39/314`, *p* = `1.31 × 10⁻⁷`; combined clusters `25/714` vs. `39/298`, *p* = `9.98 × 10⁻⁸`), and `24/205` (`11.71%`) vs. `41/316` (`12.97%`) among marker-absent reports without a selected error PT (nominal *p* = `0.687`; regulatory-ID clusters `24/205` vs. `38/297`, *p* = `0.783`; combined clusters `24/204` vs. `38/281`, *p* = `0.585`). Beyond `Tier 3B`, `11` additional serious Non-US report IDs (`8` with neonatal-qualified Section 5.1 PTs + `3` qualifying additionally through exploratory `Hypotonic-hyporesponsive episode`; `10` regulatory-ID clusters; `10` spontaneous [`7 + 3`]; `9` spontaneous clusters) were identified.

## Repository Contents

- `faers_nirsevimab_reporting_audit.py` — Live OpenFDA FAERS + FDA label audit pipeline with `--self-test` offline suite (`77/77` unit checks)
- `make_nirsevimab_figures.py` — Generates all four 300-DPI figures strictly from tracked CSVs (all internal counts/annotations derived dynamically; source fonts `≥8.0 pt` on `10.4 in` canvases)
- `build_pdf.py` — Compiles `Nirsevimab_Infant_Safety_Reporting_Preprint.md` (single source of truth for prose, tables, figures, and captions) into `Nirsevimab_Infant_Safety_Reporting_Preprint.pdf` via Chrome headless
- `Nirsevimab_Infant_Safety_Reporting_Preprint.md` / `.pdf` — Complete manuscript and compiled typeset PDF
- `faers_nirsevimab_*.csv` — 9 versioned aggregate CSV tables (`snapshot_summary`, `age_completeness`, `age_concordance`, `channel_architecture`, `hypersensitivity_ascertainment`, `indication_audit`, `label_audit`, `quarterly_series`, `statistical_contrasts`)
- `figures/fig1_age_completeness_architecture.png` through `figures/fig4_sensitivity_cohort_filtering.png` — 300-DPI publication figures

## Reproducing Locally

```bash
# 1. Run offline unit tests (OpenFDA payload/retry/cache, 6-unit age/concordance, classifiers, durations, exact CIs)
uv run --with scipy python3 faers_nirsevimab_reporting_audit.py --self-test

# 2. Run live OpenFDA FAERS & FDA label audit to regenerate all 9 CSVs
uv run --with scipy python3 faers_nirsevimab_reporting_audit.py --no-cache

# 3. Regenerate all four 300-DPI figures strictly from tracked CSVs
uv run --with matplotlib --with numpy python3 make_nirsevimab_figures.py

# 4. Compile typeset manuscript PDF (requires Chrome/Chromium)
uv run --with markdown python3 build_pdf.py
```
