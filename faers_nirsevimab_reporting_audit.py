"""Reproducible 2026 OpenFDA FAERS and FDA Prescribing Information reporting-quality audit for nirsevimab (Beyfortus).

Evaluates three RSV seasons of FAERS reports mentioning nirsevimab (2023Q4-2026Q3) for:
  1. Snapshot coverage, query-field recall, report-type composition (spontaneous vs study/other),
     seriousness preservation (serious=1, non-serious=2, unknown), country attribution (primarysourcecountry
     vs occurcountry & literal 'EU' coding), case/version progression, and multi-tier duplicate sensitivity
     (exact-signature, informative regulatory-identifier linkage, combined, and date-agnostic exact-demographic/PT);
  2. Multi-tier age completeness, ICH E2B age-unit conversion, newborn/zero-year edge cases,
     exact operational ICH E11(R1)/E2B numeric-vs-patientagegroup concordance, age-at-event >24m/adult flags,
     and product-storage/device PT stratification among completely-missing-age reports;
  3. US vs Non-US regulatory and reporting-channel architecture (literal fulfillexpeditecriteria 1/2/3,
     seriousness asymmetry, selected medication/administration-error PTs, and audited co-listed vaccine
     footprint with matching recorded start-date overlap and age-stratified comparisons among reports
     without a selected error PT and without composite markers, without pooling FAERS with VAERS);
  4. Product-role handling (OpenFDA PS/SS collapse to drugcharacterization=1; sole vs co-suspect;
     concomitant/interacting/not-administered edge cases) and descriptive drug-entry vs hierarchical
     5-category report-level indication attribution;
  5. Label-anchored hypersensitivity ascertainment against programmatically extracted verbatim excerpts
     from the untruncated November 23, 2026 FDA Prescribing Information (Sections 1, 2.1, 2.2, 4, 5.1,
     6.1 Table 3, 6.2, 8.1/8.2, 8.4), separating pure single MedDRA PTs from hierarchical composite tiers,
     decomposing RSV-specific, lack-of-effect, and nonspecific LRTI markers, evaluating constant-endpoint
     geographic contrasts across all-report, conditional, and linked-cluster denominators, quantifying
     neonatal-qualified and exploratory HHE MedDRA terms, and testing nested progressive and sensitivity filters.

Strictly descriptive reporting-quality audit: does not pool reporting systems or infer comparative
risk, causality, or clinical treatment decisions.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import csv
import hashlib
import json
import math
import re
import statistics
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from io import BytesIO
from pathlib import Path

from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio as scipy_odds_ratio

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "openfda"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

# Exhaustive union query for nirsevimab / Beyfortus across OpenFDA FAERS fields
UNION_QUERY_CLAUSES = [
    ("medicinalproduct_nirsev_wildcard", "patient.drug.medicinalproduct:NIRSEV*"),
    ("medicinalproduct_beyfort_wildcard", "patient.drug.medicinalproduct:BEYFORT*"),
    ("activesubstancename_nirsev_wildcard", "patient.drug.activesubstance.activesubstancename:NIRSEV*"),
    ("openfda_generic_name", 'patient.drug.openfda.generic_name:"NIRSEVIMAB"'),
    ("openfda_substance_name", 'patient.drug.openfda.substance_name:"NIRSEVIMAB"'),
    ("openfda_brand_name", 'patient.drug.openfda.brand_name:"BEYFORTUS"'),
]

UNION_QUERY = "(" + " OR ".join(clause for _, clause in UNION_QUERY_CLAUSES) + ")"

LABEL_QUERY = 'openfda.generic_name:"NIRSEVIMAB" OR openfda.brand_name:"BEYFORTUS"'

# ICH E2B(R2/R3) patientonsetageunit conversion factors to days
UNIT_TO_DAYS = {
    "800": 3652.5,       # Decade
    "801": 365.25,       # Year
    "802": 30.4375,      # Month (365.25 / 12)
    "803": 7.0,          # Week
    "804": 1.0,          # Day
    "805": 1.0 / 24.0,   # Hour
}

UNIT_LABELS = {
    "800": "Decade (800)",
    "801": "Year (801)",
    "802": "Month (802)",
    "803": "Week (803)",
    "804": "Day (804)",
    "805": "Hour (805)",
}

AGEGROUP_LABELS = {
    "1": "Neonate (1)",
    "2": "Infant (2)",
    "3": "Child (3)",
    "4": "Adolescent (4)",
    "5": "Adult (5)",
    "6": "Elderly (6)",
}

REPORTTYPE_LABELS = {
    "1": "Spontaneous (1)",
    "2": "Report from study (2)",
    "3": "Other (3)",
    "4": "Not available to sender (4)",
}

QUAL_LABELS = {
    "1": "Physician (1)",
    "2": "Pharmacist (2)",
    "3": "Other HCP (3)",
    "4": "Lawyer (4)",
    "5": "Consumer/Non-HCP (5)",
    "MISSING": "Missing",
}

ROLE_LABELS = {
    "sole_suspect": "Sole suspect (drugcharacterization=1 only; no other suspect drug)",
    "co_suspect": "Co-suspect (drugcharacterization=1 alongside >=1 other suspect drug)",
    "concomitant_only": "Concomitant only (drugcharacterization=2)",
    "interacting_only": "Interacting only (drugcharacterization=3)",
    "not_administered": "Drug not administered (drugcharacterization=4, E2B R3)",
}

# Non-informative batch/programme placeholder strings excluded from regulatory-ID linkage
NON_INFORMATIVE_REG_IDS = frozenset({
    "GLOBAL LP CASE",
    "GLOBAL LP",
})

# Label-anchored MedDRA Preferred Terms (strictly separating pure single PTs vs hierarchical composite clusters)
PT_EXPLICIT_ANAPH_HYP = frozenset({
    "Anaphylactic reaction",
    "Anaphylactic shock",
    "Anaphylactoid reaction",
    "Hypersensitivity",
    "Drug hypersensitivity",
    "Type I hypersensitivity",
})

PT_ANGIOEDEMA_FACIAL = frozenset({
    "Angioedema",
    "Swelling face",
    "Lip swelling",
    "Face oedema",
    "Eye swelling",
    "Periorbital swelling",
    "Periorbital oedema",
    "Swelling of eyelid",
    "Laryngeal oedema",
    "Pharyngeal swelling",
    "Tongue oedema",
    "Swollen tongue",
})

PT_URTICARIA_SYSTEMIC = frozenset({"Urticaria"})
PT_URTICARIA_ALL = frozenset({"Urticaria", "Injection site urticaria"})

# FDA Label Section 5.1 verbatim manifestations: "urticaria, dyspnea, cyanosis, and/or hypotonia"
PT_SEC51_VERBATIM = frozenset({"Urticaria", "Dyspnoea", "Cyanosis", "Hypotonia"})

# Neonatal-qualified MedDRA equivalents of Section 5.1 verbatim manifestations
PT_SEC51_NEONATAL_QUALIFIED = frozenset({
    "Neonatal dyspnoea",
    "Cyanosis neonatal",
    "Hypotonia neonatal",
})

# Exploratory pediatric extension: Hypotonic-hyporesponsive episode (not verbatim in label Section 5.1)
PT_EXPLORATORY_HHE = frozenset({"Hypotonic-hyporesponsive episode"})

# Combined neonatal-qualified + exploratory HHE extension
PT_SEC51_NEONATAL_EXT = PT_SEC51_NEONATAL_QUALIFIED | PT_EXPLORATORY_HHE

# FDA Label Section 6.1 Table 3 verbatim grouped Rash PTs
PT_SEC61_RASH = frozenset({
    "Rash",
    "Rash macular",
    "Rash maculo-papular",
    "Rash papular",
})

# FDA Label Section 6.1 Table 3 verbatim grouped Injection Site Reaction PTs
PT_SEC61_ISR = frozenset({
    "Injection site reaction",
    "Injection site pain",
    "Injection site induration",
    "Injection site oedema",
    "Injection site edema",
    "Injection site swelling",
})

# Decomposed RSV / lack-of-effect / nonspecific LRTI marker dictionaries
PT_RSV_SPECIFIC = frozenset({
    "Respiratory syncytial virus bronchiolitis",
    "Respiratory syncytial virus infection",
    "Respiratory syncytial virus test positive",
    "Pneumonia respiratory syncytial viral",
    "Respiratory syncytial virus bronchitis",
    "Respiratory syncytial virus pneumonia",
})

PT_LOE_ONLY = frozenset({
    "Drug ineffective",
    "Vaccination failure",
    "Therapeutic product effect incomplete",
    "Therapeutic product effect decreased",
    "Therapeutic product ineffective",
    "Therapeutic response decreased",
    "Treatment failure",
})

PT_NONSPEC_LRTI = frozenset({
    "Bronchiolitis",
    "Acute bronchiolitis",
    "Lower respiratory tract infection",
    "Viral lower respiratory tract infection",
    "Lower respiratory tract infection viral",
})

PT_RSV_LOE = PT_RSV_SPECIFIC | PT_LOE_ONLY | PT_NONSPEC_LRTI

# Non-RSV neurologic / seizure / BRUE co-reported PTs (descriptive audit inside marker-absent Tier 3)
PT_NEURO_SEIZURE_BRUE = frozenset({
    "Seizure",
    "Febrile convulsion",
    "Infantile spasms",
    "Generalized tonic-clonic seizure",
    "Generalised tonic-clonic seizure",
    "Clonic convulsion",
    "Tonic convulsion",
    "Status epilepticus",
    "Epilepsy",
    "Petit mal epilepsy",
    "Brief resolved unexplained event",
    "Febrile infection-related epilepsy syndrome",
    "Opisthotonus",
    "Non-epileptic paroxysmal event",
})

# Audited medication / product-use / administration error keywords in MedDRA PTs
MED_ERROR_KEYWORDS = (
    "error",
    "incorrect dose",
    "incorrect dosage",
    "incorrect product administration duration",
    "drug administered in wrong device",
    "extra dose",
    "wrong dose",
    "wrong product",
    "wrong patient received product",
    "inappropriate age",
    "expired product",
    "inappropriate schedule",
    "overdose",
    "underdose",
    "wrong technique",
    "wrong schedule",
    "product substitution",
    "incorrect route",
    "product prescribing issue",
    "product dispensing issue",
    "poor quality product",
    "product use issue",
)

# Product-storage, syringe, device, and product-quality PTs (tracked separately for missing-age stratification;
# note that presence of a product-quality/storage PT alone does not establish absence of patient exposure)
DEVICE_STORAGE_QUALITY_KEYWORDS = (
    "syringe issue",
    "needle issue",
    "device issue",
    "device defective",
    "device leakage",
    "device malfunction",
    "device physical property issue",
    "drug delivery system malfunction",
    "product packaging issue",
    "product physical issue",
    "product storage error",
    "expired product",
    "poor quality product",
)

# Subset excluding needle issue (used to reproduce the illustrative 3 US / 21 Non-US device/syringe/product-only check)
DEVICE_SYRINGE_PRODUCT_NO_NEEDLE_KEYWORDS = tuple(
    kw for kw in DEVICE_STORAGE_QUALITY_KEYWORDS if kw != "needle issue"
)

# Potential / intercepted error PTs included in the selected error-PT stratum
POTENTIAL_INTERCEPTED_ERROR_PTS = (
    "Circumstance or information capable of leading to medication error",
    "Intercepted product prescribing error",
    "Intercepted product storage error",
)

# Audited vaccine classification rules (excluding passive immunoglobulins such as HBIG,
# separating adult/maternal RSV vaccines and adult-only non-RSV vaccines from pediatric-eligible vaccines)
IMMUNOGLOBULIN_EXCLUSION_TOKENS = (
    "IMMUNE GLOBULIN",
    "IMMUNOGLOBULIN",
)

ADULT_RSV_VAX_TOKENS = (
    "ABRYSVO",
    "AREXVY",
    "MRESVIA",
    "RESPIRATORY SYNCYTIAL VIRUS VACCINE",
    "RSV VACCINE",
    "RECOMBINANT RSV GLYCOPROTEIN F ANTIGEN",
)

ADULT_ONLY_NON_RSV_VAX_TOKENS = (
    "FLUZONE HIGH-DOSE",
    "SHRINGRIX",
    "SHINGRIX",
)

PEDIATRIC_VAX_TOKENS = (
    "DTAP", "DTP", "ENGERIX", "RECOMBIVAX", "HEPATITIS B", "HEP B VAX", "EUVAX B",
    "ROTATEQ", "ROTA TEQ", "ROTARIX",
    "PREVNAR", "PREVENAR", "VAXNEUVANCE", "SYNFLORIX", "PCV 15", "PCV15", "PCV20", "PCV 20",
    "PEDIARIX", "PENTACEL", "VAXELIS", "INFANRIX", "HEXACIMA", "HEXYON", "HEXAXIM",
    "HEXAVAC", "TETRAXIM", "PENTAXIM", "KINRIX", "QUADRACEL",
    "ACTHIB", "ACT-HIB", "HIBERIX", "PEDVAXHIB", "HIB (PRP-OMP)", "HIBV", "EUHIB",
    "IPOL", "IMOVAX", "PROQUAD", "M-M-R", "M M R", "MMR", "PRIORIX",
    "VARIVAX", "VARILRIX", "SKY VARICELLA",
    "HAVRIX", "VAQTA", "BEXSERO", "TRUMENBA", "MENQUADFI", "MENVEO", "NIMENRIX",
    "MENACTRA", "NEISVAC", "MENJUGATE",
    "FLUZONE", "FLULAVAL", "FLUARIX", "FLUCELVAX", "FLUMIST", "FLUVAX", "VAXIGRIP", "INFLUVAC",
    "BCG", "ROTAVIRUS", "PNEUMOCOCCAL", "MENINGOCOCCAL", "HAEMOPHILUS", "PERTUSSIS",
    "DIPHTHERIA", "TETANUS", "POLIOMYELITIS", "POLIO", "MEASLES", "MUMPS", "RUBELLA",
    "VARICELLA", "INFLUENZA", "HEPATITIS A", "JAPANESE ENCEPHALITIS",
    "COVID-19 VACCINE", "MODERNA COVID", "SPIKEVAX", "COMIRNATY",
    "REPEVAX", "BOOSTRIX", "ADACEL",
)

EXACT_PED_VAX_MPS = frozenset({"HEP B"})

PROPHYLAXIS_INDICATION_TOKENS = (
    "PROPHYLAX",
    "IMMUNIS",
    "IMMUNIZ",
    "PREVENTION",
    "VACCINAT",
)

TARGET_DISEASE_INDICATION_EXACT = frozenset({
    "RESPIRATORY SYNCYTIAL VIRUS INFECTION",
    "RESPIRATORY SYNCYTIAL VIRUS BRONCHIOLITIS",
    "RESPIRATORY SYNCYTIAL VIRUS BRONCHITIS",
    "BRONCHIOLITIS",
    "PNEUMONIA RESPIRATORY SYNCYTIAL VIRAL",
})

INDICATION_PRECEDENCE = (
    "prophylaxis_immunisation",
    "target_disease_coded",
    "other_specified",
    "explicit_unknown",
    "blank_missing",
)


def _validate_openfda_payload(data: object, url: str, is_count_query: bool, source: str) -> dict:
    """Validate OpenFDA response payloads identically for cached and live responses.

    Enforces nonnegative integer meta.results.total (strictly excluding booleans) and
    a consistent list 'results' (non-empty when total > 0, empty when total == 0).
    """
    if not isinstance(data, dict):
        raise RuntimeError(f"OpenFDA {source} payload is not a JSON object for {url}")
    if "error" in data:
        raise RuntimeError(f"OpenFDA {source} payload contained error object {data['error']} for {url}")
    if is_count_query:
        if "results" not in data or not isinstance(data["results"], list):
            raise RuntimeError(f"OpenFDA {source} count payload missing list 'results' for {url}")
        return data
    meta = data.get("meta")
    if not isinstance(meta, dict):
        raise RuntimeError(f"OpenFDA {source} payload missing 'meta' for {url}")
    meta_res = meta.get("results")
    if not isinstance(meta_res, dict):
        raise RuntimeError(f"OpenFDA {source} payload missing 'meta.results' for {url}")
    total = meta_res.get("total")
    if isinstance(total, bool) or not isinstance(total, int) or total < 0:
        raise RuntimeError(f"OpenFDA {source} payload has invalid 'meta.results.total' ({total!r}) for {url}")
    results = data.get("results")
    if not isinstance(results, list):
        raise RuntimeError(f"OpenFDA {source} payload missing list 'results' for {url}")
    if total == 0 and len(results) != 0:
        raise RuntimeError(f"OpenFDA {source} payload had total==0 but nonempty 'results' (len={len(results)}) for {url}")
    if total > 0 and len(results) == 0:
        raise RuntimeError(f"OpenFDA {source} payload had total>0 but empty 'results' for {url}")
    if len(results) > total:
        raise RuntimeError(f"OpenFDA {source} payload had len(results)={len(results)} > total={total} for {url}")
    return data


def fetch_json(
    url: str,
    retries: int = 5,
    use_cache: bool = True,
    opener=None,
    sleep_base: float = 0.6,
    cache_dir: Path | None = None,
) -> dict:
    """Strict OpenFDA JSON fetcher with identical validation for cached and live payloads."""
    is_count_query = "count=" in urllib.parse.urlparse(url).query
    active_cache_dir = cache_dir if cache_dir is not None else CACHE_DIR
    cache_path = None
    if use_cache and (opener is None or cache_dir is not None):
        active_cache_dir.mkdir(parents=True, exist_ok=True)
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        cache_path = active_cache_dir / f"{key}.json"
        if cache_path.exists():
            try:
                cached = json.loads(cache_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Corrupt cached JSON at {cache_path} for {url}") from exc
            return _validate_openfda_payload(cached, url, is_count_query, source="cached")

    open_fn = opener if opener is not None else urllib.request.urlopen
    last_err: Exception | None = None

    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-nirsevimab-audit/2.0"})
        try:
            with open_fn(req, timeout=30) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            try:
                data = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Non-JSON HTTP 200 OpenFDA response for {url}") from exc
            validated = _validate_openfda_payload(data, url, is_count_query, source="live")
            if cache_path is not None:
                cache_path.write_text(json.dumps(validated), encoding="utf-8")
            return validated

        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", errors="replace")
            except Exception:
                body = ""
            parsed_err = None
            try:
                parsed_obj = json.loads(body) if body else None
                if isinstance(parsed_obj, dict) and isinstance(parsed_obj.get("error"), dict):
                    parsed_err = parsed_obj["error"]
            except json.JSONDecodeError:
                parsed_err = None

            if parsed_err:
                code = str(parsed_err.get("code", ""))
                msg = str(parsed_err.get("message", ""))
                if exc.code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
                    zero = {"meta": {"results": {"total": 0}}, "results": []}
                    if cache_path is not None:
                        cache_path.write_text(json.dumps(zero), encoding="utf-8")
                    return zero
                if code == "NOT_FOUND" and exc.code != 404:
                    raise RuntimeError(
                        f"OpenFDA anomalous HTTP {exc.code} with NOT_FOUND payload ({msg}) for {url}"
                    )
                if code == "ENDPOINT_NOT_FOUND" or exc.code in (400, 403, 404):
                    raise RuntimeError(f"OpenFDA fatal HTTP {exc.code} ({code}): {msg} for {url}")

            if exc.code in (429, 500, 502, 503, 504):
                last_err = RuntimeError(f"OpenFDA transient HTTP {exc.code}: {body[:200]}")
                time.sleep(sleep_base * (attempt + 1))
                continue
            raise RuntimeError(f"OpenFDA non-retryable HTTP {exc.code}: {body[:200]} for {url}") from exc

        except RuntimeError:
            raise
        except Exception as exc:
            last_err = exc
            time.sleep(sleep_base * (attempt + 1))

    raise RuntimeError(f"OpenFDA exhausted {retries} retries for {url}: {last_err}")


def build_openfda_url(base: str, search: str, limit: int = 1, skip: int = 0) -> str:
    params = {"search": search, "limit": str(limit)}
    if skip > 0:
        params["skip"] = str(skip)
    return base + "?" + urllib.parse.urlencode(params, safe=':+."()*')


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score 95% confidence interval for a binomial proportion (returned as percentages 0-100)."""
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / n)) / denom
    return (max(0.0, 100.0 * (center - half)), min(100.0, 100.0 * (center + half)))


def fisher_or_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    """Sample cross-product odds ratio, conditional exact 95% CI, and two-sided Fisher exact p-value."""
    table = [[a, b], [c, d]]
    odds_ratio_sample, p_val = fisher_exact(table, alternative="two-sided")
    res = scipy_odds_ratio(table, kind="conditional")
    ci = res.confidence_interval(confidence_level=0.95)
    return (float(odds_ratio_sample), float(ci.low), float(ci.high), float(p_val))


def fmt_or_bound(val: float) -> str:
    if math.isinf(val):
        return "inf"
    if math.isnan(val):
        return "nan"
    return f"{val:.3f}"


def is_nirsevimab_drug(dr: dict) -> bool:
    mp = (dr.get("medicinalproduct") or "").upper()
    act = ((dr.get("activesubstance") or {}).get("activesubstancename") or "").upper()
    ofda = dr.get("openfda") or {}
    gns = [str(x).upper() for x in ofda.get("generic_name", [])]
    sns = [str(x).upper() for x in ofda.get("substance_name", [])]
    bns = [str(x).upper() for x in ofda.get("brand_name", [])]
    return (
        "NIRSEV" in mp
        or "BEYFORT" in mp
        or "NIRSEV" in act
        or any("NIRSEV" in x for x in gns + sns)
        or any("BEYFORT" in x for x in bns)
    )


def classify_other_vaccine(dr: dict) -> str:
    """Classify a non-nirsevimab drug entry into audited vaccine categories.

    Returns one of:
      - 'adult_rsv_vaccine' (Abrysvo, Arexvy, mRESVIA, RSVpreF antigen)
      - 'adult_only_vaccine' (Fluzone High-Dose, Shingrix)
      - 'pediatric_eligible_vaccine' (routine childhood / pediatric-eligible active vaccines)
      - 'non_vaccine' (includes passive immunoglobulins such as HBIG and passive RSV mAbs)
    """
    if is_nirsevimab_drug(dr):
        return "non_vaccine"
    mp = (dr.get("medicinalproduct") or "").upper().strip()
    act = ((dr.get("activesubstance") or {}).get("activesubstancename") or "").upper().strip()
    ofda = dr.get("openfda") or {}
    pcs = " ".join(str(x).upper() for x in (ofda.get("pharm_class_epc", []) + ofda.get("pharm_class_moa", [])))
    blob = f"{mp} {act} {pcs}"
    if any(tok in blob for tok in IMMUNOGLOBULIN_EXCLUSION_TOKENS):
        return "non_vaccine"
    if any(tok in blob for tok in ADULT_RSV_VAX_TOKENS):
        return "adult_rsv_vaccine"
    if any(tok in blob for tok in ADULT_ONLY_NON_RSV_VAX_TOKENS):
        return "adult_only_vaccine"
    if mp in EXACT_PED_VAX_MPS or any(tok in blob for tok in PEDIATRIC_VAX_TOKENS):
        return "pediatric_eligible_vaccine"
    if "VACCIN" in blob and "RSV" not in blob and "RESPIRATORY SYNCYTIAL" not in blob:
        return "pediatric_eligible_vaccine"
    return "non_vaccine"


def parse_yyyymmdd(val: object) -> datetime | None:
    if not val:
        return None
    s = str(val).strip()
    if len(s) != 8 or not s.isdigit():
        return None
    try:
        return datetime.strptime(s, "%Y%m%d")
    except ValueError:
        return None


# Compatible patientagegroup codes for imprecise zero-coded ages in coarse units
AMBIGUOUS_ZERO_COMPATIBLE = {
    "AMBIGUOUS_0DEC": frozenset({"1", "2", "3"}),  # 0 decades spans 0 to <10 years (Neonate, Infant, Child)
    "AMBIGUOUS_0Y": frozenset({"1", "2"}),         # 0 years spans 0 to <1 year (Neonate, Infant)
    "AMBIGUOUS_0M": frozenset({"1", "2"}),         # 0 months spans 0 to <1 month (~30.44 d; Neonate, Infant)
}


def convert_age_to_days(age_num, age_unit: str) -> Fraction:
    """Keep the submitted decimal precision when assigning age bands."""
    if age_unit not in UNIT_TO_DAYS:
        raise ValueError(f"Unsupported ICH E2B age unit code: {age_unit!r}")
    value = Fraction(str(age_num))
    if value < 0:
        raise ValueError(f"Negative age: {age_num!r}")
    if age_unit == "805":
        return value / 24
    return value * Fraction(str(UNIT_TO_DAYS[age_unit]))


def within_age_band(days, zero_span, lower, upper, *, inclusive_upper=False):
    """A coarse zero must fit entirely inside the requested age band."""
    if days is None or days < lower:
        return False
    if zero_span:
        return days + zero_span <= upper
    return days <= upper if inclusive_upper else days < upper


def expected_ich_e11_agegroup(age_num: float | None, age_unit: str, age_days: float | None = None) -> str:
    """Explicit numeric-age to patientagegroup mapping across all six ICH E2B units (800-805).

    Applies ICH E11(R1) §2.5 pediatric cutoffs paired with chosen operational adult (18 y) and
    elderly (65 y) half-open boundaries (raising ValueError on unsupported unit codes or invalid ages):
      - Neonate (1): 0 to <28 days (<672 hours, <4 weeks)
      - Infant (2): 28 days to <24 months (<730.5 days, <2 years)
      - Child (3): 2 years (730.5 days) to <12 years (4,383.0 days)
      - Adolescent (4): 12 years to <18 years (6,574.5 days; chosen operational cutoff)
      - Adult (5): 18 years to <65 years (23,741.25 days; chosen operational cutoff)
      - Elderly (6): >=65 years (23,741.25 days; chosen operational cutoff)
    Imprecise zero entries in coarse units return explicit ambiguous codes:
      - 0 decades (800) -> 'AMBIGUOUS_0DEC'
      - 0 years (801)   -> 'AMBIGUOUS_0Y'
      - 0 months (802)  -> 'AMBIGUOUS_0M'
    Zero weeks (803), zero days (804), and zero hours (805) unambiguously fall in <28 days -> '1'.
    """
    if age_unit not in UNIT_TO_DAYS:
        raise ValueError(f"Unsupported ICH E2B age unit code: {age_unit!r}")
    if age_num is None or isinstance(age_num, bool) or math.isnan(age_num) or math.isinf(age_num) or age_num < 0.0:
        raise ValueError(f"Invalid numeric age value: {age_num!r}")
    computed_days = convert_age_to_days(age_num, age_unit) if age_days is None else age_days
    if math.isnan(computed_days) or math.isinf(computed_days) or computed_days < 0.0:
        raise ValueError(f"Invalid converted age in days: {computed_days!r}")

    if age_num == 0.0:
        if age_unit == "800":
            return "AMBIGUOUS_0DEC"
        if age_unit == "801":
            return "AMBIGUOUS_0Y"
        if age_unit == "802":
            return "AMBIGUOUS_0M"
        return "1"

    if computed_days < 28.0:
        return "1"
    if computed_days < 730.5:
        return "2"
    if computed_days < 365.25 * 12.0:
        return "3"
    if computed_days < 365.25 * 18.0:
        return "4"
    if computed_days < 365.25 * 65.0:
        return "5"
    return "6"


def evaluate_age_concordance(exp_ag: str, obs_ag: str) -> tuple[str, str]:
    """Classify dual-coded numeric-vs-patientagegroup agreement, separating exact match from ambiguous compatibility."""
    if exp_ag in AGEGROUP_LABELS and exp_ag == obs_ag:
        return ("exact", "Concordant (exact operational match)")
    if exp_ag in AMBIGUOUS_ZERO_COMPATIBLE and obs_ag in AMBIGUOUS_ZERO_COMPATIBLE[exp_ag]:
        return ("compatible_ambiguous", f"Compatible ambiguous zero-coded entry ({exp_ag}; not exact)")
    return ("discordant", f"Discordant (expected {exp_ag}, observed {obs_ag})")


def classify_age_record(age_raw: object, unit_raw: object, agegroup_raw: object) -> dict:
    """Parse ICH E2B age fields using operational half-open strata while keeping the separate FDA <=24m rule."""
    a_str = "" if age_raw is None else str(age_raw).strip()
    u_str = "" if unit_raw is None else str(unit_raw).strip()
    g_str = "" if agegroup_raw is None else str(agegroup_raw).strip()

    has_unit = u_str in UNIT_TO_DAYS
    has_ag = g_str in AGEGROUP_LABELS
    if u_str and not has_unit:
        raise ValueError(f"Unsupported ICH E2B age unit code: {u_str!r}")
    num_val = Fraction(a_str) if a_str else None
    if num_val is not None and num_val < 0:
        raise ValueError(f"Negative age: {a_str!r}")
    days = convert_age_to_days(a_str, u_str) if a_str and has_unit else None
    is_age_zero = days == 0
    is_age_zero_decades = is_age_zero and u_str == "800"
    is_age_zero_years = is_age_zero and u_str == "801"
    is_age_zero_months = is_age_zero and u_str == "802"
    zero_span = UNIT_TO_DAYS[u_str] if is_age_zero and u_str in ("800", "801", "802") else 0

    if days is not None and days >= 0.0:
        tier = "numeric_age"
        if is_age_zero_decades:
            stratum = "age_zero_decades_ambiguous_lt10y"
        elif is_age_zero_years:
            stratum = "age_zero_years_ambiguous_lt1y"
        elif is_age_zero_months:
            stratum = "age_zero_months_ambiguous_lt1m"
        elif days < 28.0:
            stratum = "neonate_0_27d"
        elif days <= 365.25:
            stratum = "infant_28d_12m"
        elif days <= 730.5:
            stratum = "age_gt12m_24m"
        elif days < 365.25 * 18.0:
            stratum = "child_adolescent_gt24m_lt18y"
        else:
            stratum = "adult_ge18y"
    elif has_ag:
        tier = "agegroup_only"
        stratum = f"agegroup_only_{g_str}"
    else:
        tier = "completely_missing"
        stratum = "completely_missing"

    # Separate FDA label inclusive <=24 months inclusion rules (0 decades spans 0-<10y and is excluded from <=24m)
    in_numeric_only_24m = within_age_band(days, zero_span, 0, 730.5, inclusive_upper=True)
    in_recovered_pediatric_24m = in_numeric_only_24m or (
        days is None and g_str in ("1", "2")
    )
    in_positive_numeric_24m = (days is not None and 0.0 < days <= 730.5)

    # Age-at-event flags (>24m numeric or Adult/Elderly patientagegroup; cannot establish age at dosing)
    is_adult_ge18 = (days is not None and days >= 365.25 * 18.0) or (days is None and g_str in ("5", "6"))
    is_older_age_at_event_gt24m_or_adult = (days is not None and days > 730.5) or (
        days is None and g_str in ("5", "6")
    )

    exp_ag = expected_ich_e11_agegroup(num_val, u_str, days) if tier == "numeric_age" else "NOT_APPLICABLE"

    return {
        "age_tier": tier,
        "age_stratum": stratum,
        "age_num": float(num_val) if num_val is not None else None,
        "age_unit": u_str if has_unit else "MISSING",
        "age_group": g_str if has_ag else "MISSING",
        "expected_ich_agegroup": exp_ag,
        "age_days": days,
        "is_age_zero": is_age_zero,
        "is_age_zero_decades": is_age_zero_decades,
        "is_age_zero_years": is_age_zero_years,
        "is_age_zero_months": is_age_zero_months,
        "zero_span_days": zero_span,
        "in_recovered_pediatric_24m": in_recovered_pediatric_24m,
        "in_numeric_only_24m": in_numeric_only_24m,
        "in_positive_numeric_24m": in_positive_numeric_24m,
        "is_adult_ge18": is_adult_ge18,
        "is_older_age_at_event_gt24m_or_adult": is_older_age_at_event_gt24m_or_adult,
    }


def fetch_all_nirsevimab_records(use_cache: bool = True) -> tuple[dict, list[dict], dict[str, int]]:
    """Fetch complete OpenFDA FAERS union dataset (limit=100 pagination) plus single-clause recall counts."""
    clause_counts: dict[str, int] = {}
    for label, clause in UNION_QUERY_CLAUSES:
        url = build_openfda_url(API_EVENT, clause, limit=1)
        payload = fetch_json(url, use_cache=use_cache)
        clause_counts[label] = payload["meta"]["results"]["total"]
        time.sleep(0.08)

    first_url = build_openfda_url(API_EVENT, UNION_QUERY, limit=100, skip=0)
    first = fetch_json(first_url, use_cache=use_cache)
    meta = first["meta"]
    total = meta["results"]["total"]
    records = list(first["results"])
    for skip in range(100, total, 100):
        page_url = build_openfda_url(API_EVENT, UNION_QUERY, limit=100, skip=skip)
        chunk = fetch_json(page_url, use_cache=use_cache)
        records.extend(chunk["results"])
        time.sleep(0.08)

    if len(records) != total:
        raise RuntimeError(f"Expected {total} union records from OpenFDA FAERS, retrieved {len(records)}")
    return meta, records, clause_counts


def fetch_beyfortus_label(use_cache: bool = True) -> tuple[dict, dict]:
    """Fetch full untruncated Beyfortus FDA Prescribing Information from OpenFDA drug/label."""
    url = build_openfda_url(API_LABEL, LABEL_QUERY, limit=5)
    payload = fetch_json(url, use_cache=use_cache)
    if not payload["results"]:
        raise RuntimeError("No Beyfortus FDA label found in OpenFDA drug/label endpoint")
    results = sorted(payload["results"], key=lambda r: str(r.get("effective_time") or ""), reverse=True)
    return payload["meta"], results[0]


def _classify_indication_str(ind_raw: str) -> str:
    if not ind_raw:
        return "blank_missing"
    if ind_raw == "PRODUCT USED FOR UNKNOWN INDICATION":
        return "explicit_unknown"
    if any(tok in ind_raw for tok in PROPHYLAXIS_INDICATION_TOKENS):
        return "prophylaxis_immunisation"
    if ind_raw in TARGET_DISEASE_INDICATION_EXACT:
        return "target_disease_coded"
    return "other_specified"


def _hierarchical_indication(cats: set[str]) -> str:
    for c in INDICATION_PRECEDENCE:
        if c in cats:
            return c
    return "blank_missing"


def parse_report_rows(records: list[dict]) -> tuple[list[dict], list[dict], Counter]:
    """Extract normalized report-level rows, drug-entry-level nirsevimab rows, and raw PT occurrence counts."""
    report_rows: list[dict] = []
    nirs_drug_entries: list[dict] = []
    raw_pt_occurrences: Counter = Counter()

    for r in records:
        p = r.get("patient") or {}
        raw_pts = [rx.get("reactionmeddrapt") for rx in (p.get("reaction") or []) if rx.get("reactionmeddrapt")]
        for pt in raw_pts:
            raw_pt_occurrences[pt] += 1
        pts = frozenset(raw_pts)
        has_dup_pt_within_report = len(raw_pts) != len(pts)

        drugs = p.get("drug") or []
        nirs_drugs = [d for d in drugs if is_nirsevimab_drug(d)]
        other_drugs = [d for d in drugs if not is_nirsevimab_drug(d)]

        nirs_roles = {str(d.get("drugcharacterization")) for d in nirs_drugs if d.get("drugcharacterization")}
        other_suspect = any(str(d.get("drugcharacterization")) == "1" for d in other_drugs)
        if "1" in nirs_roles:
            role_cat = "co_suspect" if other_suspect else "sole_suspect"
        elif "2" in nirs_roles:
            role_cat = "concomitant_only"
        elif "3" in nirs_roles:
            role_cat = "interacting_only"
        elif "4" in nirs_roles:
            role_cat = "not_administered"
        else:
            role_cat = "other"
        is_suspect = "1" in nirs_roles

        # Age parsing (evaluated before vaccine context so adult-age reports can be distinguished)
        age_info = classify_age_record(
            p.get("patientonsetage"),
            p.get("patientonsetageunit"),
            p.get("patientagegroup"),
        )

        # Audited co-listed vaccine classification & start-date overlap
        ped_elig_drugs = [d for d in other_drugs if classify_other_vaccine(d) == "pediatric_eligible_vaccine"]
        has_ped_vax_any = bool(ped_elig_drugs)
        has_ped_vax = has_ped_vax_any and (not age_info["is_adult_ge18"])
        has_adult_rsv_vax = any(classify_other_vaccine(d) == "adult_rsv_vaccine" for d in other_drugs)
        has_adult_only_vax = any(classify_other_vaccine(d) == "adult_only_vaccine" for d in other_drugs)

        nirs_complete_dates = {
            str(d.get("drugstartdate")).strip()
            for d in nirs_drugs
            if parse_yyyymmdd(d.get("drugstartdate")) is not None
        }
        pvax_complete_dates = {
            str(d.get("drugstartdate")).strip()
            for d in ped_elig_drugs
            if parse_yyyymmdd(d.get("drugstartdate")) is not None
        }
        if not has_ped_vax:
            ped_vax_date_status = "none"
        elif not nirs_complete_dates or not pvax_complete_dates:
            ped_vax_date_status = "missing_comparable_dates"
        elif nirs_complete_dates & pvax_complete_dates:
            ped_vax_date_status = "same_day_match"
        else:
            ped_vax_date_status = "documented_non_matching"

        # Drug-entry-level & hierarchical 5-category report-level indication attribution
        r_nirs_ind_cats: set[str] = set()
        r_any_ind_cats: set[str] = set()
        for d in drugs:
            ind_raw = (d.get("drugindication") or "").upper().strip()
            ind_cat = _classify_indication_str(ind_raw)
            r_any_ind_cats.add(ind_cat)
            if is_nirsevimab_drug(d):
                r_nirs_ind_cats.add(ind_cat)
                nirs_drug_entries.append({
                    "safetyreportid": str(r.get("safetyreportid") or ""),
                    "primarysourcecountry": r.get("primarysourcecountry") or "MISSING",
                    "is_us": (r.get("primarysourcecountry") == "US"),
                    "drugcharacterization": str(d.get("drugcharacterization") or "MISSING"),
                    "medicinalproduct": (d.get("medicinalproduct") or "").upper().strip(),
                    "indication_raw": ind_raw or "MISSING",
                    "indication_cat": ind_cat,
                })
        nirs_ind_hier = _hierarchical_indication(r_nirs_ind_cats)
        any_ind_hier = _hierarchical_indication(r_any_ind_cats)

        # Administrative start-to-stop / start-to-initial-receive / start-to-latest-receipt durations
        rd_init_str = str(r.get("receivedate") or "")
        rd_lat_str = str(r.get("receiptdate") or "")
        rd_init_dt = parse_yyyymmdd(rd_init_str)
        rd_lat_dt = parse_yyyymmdd(rd_lat_str)

        dur_start_to_init: int | None = None
        dur_start_to_latest: int | None = None
        dur_start_to_stop: int | None = None
        for d in nirs_drugs:
            sd = parse_yyyymmdd(d.get("drugstartdate"))
            ed = parse_yyyymmdd(d.get("drugenddate"))
            if sd and rd_init_dt and (rd_init_dt - sd).days >= 0:
                val = (rd_init_dt - sd).days
                dur_start_to_init = val if dur_start_to_init is None else min(dur_start_to_init, val)
            if sd and rd_lat_dt and (rd_lat_dt - sd).days >= 0:
                val = (rd_lat_dt - sd).days
                dur_start_to_latest = val if dur_start_to_latest is None else min(dur_start_to_latest, val)
            if sd and ed and (ed - sd).days >= 0:
                val = (ed - sd).days
                dur_start_to_stop = val if dur_start_to_stop is None else min(dur_start_to_stop, val)

        # RSV season & quarter by initial receivedate
        if len(rd_init_str) >= 6 and rd_init_str[:6].isdigit():
            yr = rd_init_str[:4]
            qtr = (int(rd_init_str[4:6]) - 1) // 3 + 1
            year_quarter = f"{yr}Q{qtr}"
        else:
            year_quarter = "UNKNOWN"

        if "20231001" <= rd_init_str <= "20240930":
            season = "2023-2024"
        elif "20241001" <= rd_init_str <= "20250930":
            season = "2024-2025"
        elif "20251001" <= rd_init_str <= "20260930":
            season = "2025-2026"
        else:
            season = "Other"

        psc = r.get("primarysourcecountry") or "MISSING"
        occ = r.get("occurcountry") or "MISSING"
        is_us = psc == "US"
        qual = str((r.get("primarysource") or {}).get("qualification") or "MISSING")
        report_type = str(r.get("reporttype") or "MISSING")
        expedite_code = str(r.get("fulfillexpeditecriteria") or "MISSING")
        has_companynumb = bool((r.get("companynumb") or "").strip())

        serious_raw = str(r.get("serious") or "").strip()
        if serious_raw == "1":
            serious_status = "serious"
        elif serious_raw == "2":
            serious_status = "non_serious"
        else:
            serious_status = "unknown"
        serious = serious_status == "serious"

        # Decomposed RSV / LOE / nonspecific LRTI markers
        has_rsv_specific = bool(pts & PT_RSV_SPECIFIC)
        has_loe_pt = bool(pts & PT_LOE_ONLY)
        has_nonspec_lrti = bool(pts & PT_NONSPEC_LRTI)
        has_rsv_loe = has_rsv_specific or has_loe_pt or has_nonspec_lrti
        has_loe_without_rsv = has_loe_pt and not has_rsv_specific
        has_nonspec_lrti_only = has_nonspec_lrti and not (has_rsv_specific or has_loe_pt)

        has_med_err = any(kw in pt.lower() for pt in pts for kw in MED_ERROR_KEYWORDS)
        has_dev_stor_qual = any(kw in pt.lower() for pt in pts for kw in DEVICE_STORAGE_QUALITY_KEYWORDS)
        only_dev_stor_qual_pts = bool(pts) and all(
            any(kw in pt.lower() for kw in DEVICE_STORAGE_QUALITY_KEYWORDS) for pt in pts
        )
        only_dev_syr_prod_no_needle_pts = bool(pts) and all(
            any(kw in pt.lower() for kw in DEVICE_SYRINGE_PRODUCT_NO_NEEDLE_KEYWORDS) for pt in pts
        )
        only_no_adverse_event_pt = pts == frozenset({"No adverse event"})
        has_neuro_brue = bool(pts & PT_NEURO_SEIZURE_BRUE)

        # Hypersensitivity tiers
        has_tier1_anaph_hyp = bool(pts & PT_EXPLICIT_ANAPH_HYP)
        has_angio_facial = bool(pts & PT_ANGIOEDEMA_FACIAL)
        has_urt_sys = bool(pts & PT_URTICARIA_SYSTEMIC)
        has_urt_all = bool(pts & PT_URTICARIA_ALL)
        has_tier2_strict_imm = bool(pts & (PT_EXPLICIT_ANAPH_HYP | PT_ANGIOEDEMA_FACIAL | PT_URTICARIA_SYSTEMIC))
        has_tier2_strict_imm_incl_isu = bool(pts & (PT_EXPLICIT_ANAPH_HYP | PT_ANGIOEDEMA_FACIAL | PT_URTICARIA_ALL))
        has_tier3a_sec51_verbatim = bool(pts & PT_SEC51_VERBATIM)
        has_tier3b_sec51_plus_t1 = bool(pts & (PT_SEC51_VERBATIM | PT_EXPLICIT_ANAPH_HYP))
        has_tier3c_sec51_expanded = bool(pts & (PT_SEC51_VERBATIM | PT_EXPLICIT_ANAPH_HYP | PT_SEC51_NEONATAL_EXT))
        has_neonatal_qual_only = bool(pts & PT_SEC51_NEONATAL_QUALIFIED) and not has_tier3b_sec51_plus_t1
        has_hhe_only = bool(pts & PT_EXPLORATORY_HHE) and not (has_tier3b_sec51_plus_t1 or bool(pts & PT_SEC51_NEONATAL_QUALIFIED))
        has_neonatal_ext_only = bool(pts & PT_SEC51_NEONATAL_EXT) and not has_tier3b_sec51_plus_t1
        has_tier4_sec61_rash = bool(pts & PT_SEC61_RASH)
        has_sec61_isr = bool(pts & PT_SEC61_ISR)

        # Exact-signature near-duplicate key (includes initial receivedate)
        dup_sig = (
            psc,
            rd_init_str,
            p.get("patientonsetage"),
            p.get("patientonsetageunit"),
            p.get("patientagegroup"),
            p.get("patientsex"),
            r.get("serious"),
            tuple(sorted(pts)),
        )
        # Date-agnostic near-duplicate signature (exploratory matching sensitivity)
        fuzzy_sig = (
            psc,
            p.get("patientonsetage"),
            p.get("patientonsetageunit"),
            p.get("patientagegroup"),
            p.get("patientsex"),
            r.get("serious"),
            tuple(sorted(pts)),
        )

        # Informative regulatory identifiers (companynumb & reportduplicate.duplicatenumb, excluding generic tags)
        informative_reg_ids: set[str] = set()
        cn = (r.get("companynumb") or "").strip().upper()
        if cn and cn not in NON_INFORMATIVE_REG_IDS:
            informative_reg_ids.add(cn)
        rd_dup = r.get("reportduplicate")
        dup_items = [rd_dup] if isinstance(rd_dup, dict) else (rd_dup if isinstance(rd_dup, list) else [])
        for item in dup_items:
            if isinstance(item, dict):
                dn = (item.get("duplicatenumb") or "").strip().upper()
                if dn and dn not in NON_INFORMATIVE_REG_IDS:
                    informative_reg_ids.add(dn)

        has_sex = str(p.get("patientsex") or "") in ("1", "2")
        has_weight = p.get("patientweight") is not None and str(p.get("patientweight")).strip() != ""

        report_rows.append({
            "safetyreportid": str(r.get("safetyreportid") or ""),
            "safetyreportversion": int(r.get("safetyreportversion") or 1),
            "reporttype": report_type,
            "is_spontaneous": report_type == "1",
            "fulfillexpeditecriteria": expedite_code,
            "has_companynumb": has_companynumb,
            "receivedate": rd_init_str,
            "receiptdate": rd_lat_str,
            "transmissiondate": str(r.get("transmissiondate") or ""),
            "year_quarter": year_quarter,
            "season": season,
            "in_touffaha_window": rd_init_str <= "20250331",
            "receipt_after_20250331": rd_lat_str > "20250331",
            "primarysourcecountry": psc,
            "occurcountry": occ,
            "is_us": is_us,
            "qualification": qual,
            "serious_status": serious_status,
            "serious": serious,
            "hosp": str(r.get("seriousnesshospitalization") or "") == "1",
            "death": str(r.get("seriousnessdeath") or "") == "1",
            "lifethreat": str(r.get("seriousnesslifethreatening") or "") == "1",
            "role_cat": role_cat,
            "is_suspect": is_suspect,
            "n_nirs_entries": len(nirs_drugs),
            "has_ped_vax": has_ped_vax,
            "has_ped_vax_any_age": has_ped_vax_any,
            "ped_vax_date_status": ped_vax_date_status,
            "has_adult_rsv_vax": has_adult_rsv_vax,
            "has_adult_only_vax": has_adult_only_vax,
            "has_any_vax": has_ped_vax_any or has_adult_rsv_vax or has_adult_only_vax,
            "has_sex": has_sex,
            "has_weight": has_weight,
            "has_dup_pt_within_report": has_dup_pt_within_report,
            "nirs_ind_hier": nirs_ind_hier,
            "any_ind_hier": any_ind_hier,
            "nirs_ind_known": bool(r_nirs_ind_cats - {"blank_missing", "explicit_unknown"}),
            "nirs_ind_proph": "prophylaxis_immunisation" in r_nirs_ind_cats,
            "nirs_ind_target_dis": "target_disease_coded" in r_nirs_ind_cats,
            "any_ind_known": bool(r_any_ind_cats - {"blank_missing", "explicit_unknown"}),
            "any_ind_proph": "prophylaxis_immunisation" in r_any_ind_cats,
            "dur_start_to_init": dur_start_to_init,
            "dur_start_to_latest": dur_start_to_latest,
            "dur_start_to_stop": dur_start_to_stop,
            "has_rsv_specific": has_rsv_specific,
            "has_loe_without_rsv": has_loe_without_rsv,
            "has_nonspec_lrti_only": has_nonspec_lrti_only,
            "has_rsv_loe": has_rsv_loe,
            "has_med_err": has_med_err,
            "has_dev_stor_qual": has_dev_stor_qual,
            "only_dev_stor_qual_pts": only_dev_stor_qual_pts,
            "only_dev_syr_prod_no_needle_pts": only_dev_syr_prod_no_needle_pts,
            "only_no_adverse_event_pt": only_no_adverse_event_pt,
            "has_neuro_brue": has_neuro_brue,
            "has_tier1_anaph_hyp": has_tier1_anaph_hyp,
            "has_angio_facial": has_angio_facial,
            "has_urt_sys": has_urt_sys,
            "has_urt_all": has_urt_all,
            "has_tier2_strict_imm": has_tier2_strict_imm,
            "has_tier2_strict_imm_incl_isu": has_tier2_strict_imm_incl_isu,
            "has_tier3a_sec51_verbatim": has_tier3a_sec51_verbatim,
            "has_tier3b_sec51_plus_t1": has_tier3b_sec51_plus_t1,
            "has_tier3c_sec51_expanded": has_tier3c_sec51_expanded,
            "has_neonatal_qual_only": has_neonatal_qual_only,
            "has_hhe_only": has_hhe_only,
            "has_neonatal_ext_only": has_neonatal_ext_only,
            "has_tier4_sec61_rash": has_tier4_sec61_rash,
            "has_sec61_isr": has_sec61_isr,
            "pts": pts,
            "dup_sig": dup_sig,
            "fuzzy_sig": fuzzy_sig,
            "informative_reg_ids": frozenset(informative_reg_ids),
            **age_info,
        })

    return report_rows, nirs_drug_entries, raw_pt_occurrences


def _check_disjoint_ids(name: str, ids1: set[str], ids2: set[str]) -> None:
    if not ids1.isdisjoint(ids2):
        raise RuntimeError(f"Non-disjoint groups in Fisher contrast '{name}': overlap={sorted(ids1 & ids2)}")


def build_union_find_clusters(sids: list[str], edges: list[tuple[str, str]]) -> tuple[dict[str, str], list[list[str]]]:
    """Compute connected components for duplicate-linkage sensitivity analyses."""
    parent = {s: s for s in sids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    comps: dict[str, list[str]] = defaultdict(list)
    for s in sids:
        comps[find(s)].append(s)
    sid_to_root = {s: find(s) for s in sids}
    multi_clusters = [sorted(v) for v in comps.values() if len(v) > 1]
    return sid_to_root, multi_clusters


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def median_iqr_str(vals: list[int], denom: int) -> tuple[str, int, str]:
    """Summarize administrative durations: inclusive IQR for n>=4, explicit range for n=2-3, single value for n=1."""
    n = len(vals)
    if n == 0:
        return ("", 0, f"NA (n = 0/{denom} with dates)")
    s = sorted(vals)
    med = statistics.median(s)
    if n >= 4:
        qs = statistics.quantiles(s, n=4, method="inclusive")
        q25, q75 = qs[0], qs[2]
        return (f"{med:.1f}", n, f"{med:.1f} d (IQR {q25:.1f}–{q75:.1f}; n = {n}/{denom} with dates)")
    if n >= 2:
        return (f"{med:.1f}", n, f"{med:.1f} d (range {s[0]:.1f}–{s[-1]:.1f}; n = {n}/{denom} with dates)")
    return (f"{s[0]:.1f}", 1, f"{s[0]:.1f} d (single value; n = 1/{denom} with dates)")


def _norm_ws(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def _extract_verbatim_substring(section_text: str, start_anchor: str, end_anchor: str) -> str:
    """Extract an exact verbatim substring from whitespace-normalized OpenFDA label text."""
    norm = _norm_ws(section_text)
    i0 = norm.find(start_anchor)
    if i0 < 0:
        raise RuntimeError(f"Verbatim start anchor not found in FDA label text: {start_anchor!r}")
    i1 = norm.find(end_anchor, i0)
    if i1 < 0:
        raise RuntimeError(f"Verbatim end anchor not found in FDA label text: {end_anchor!r}")
    excerpt = norm[i0 : i1 + len(end_anchor)]
    assert excerpt in norm
    return excerpt


def export_all_tables(
    event_meta: dict,
    label_meta: dict,
    label_rec: dict,
    clause_counts: dict[str, int],
    report_rows: list[dict],
    nirs_drug_entries: list[dict],
    raw_pt_occurrences: Counter,
) -> dict:
    """Compute and export all 9 versioned aggregate CSVs and return summary validation dict."""
    n_total = len(report_rows)
    sids = [r["safetyreportid"] for r in report_rows]
    if len(set(sids)) != n_total:
        raise RuntimeError(f"Duplicate safetyreportid detected: {n_total} rows vs {len(set(sids))} unique IDs")

    # Multi-tier duplicate linkage sensitivity analyses
    sig_groups: dict[tuple, list[str]] = defaultdict(list)
    fuzzy_groups: dict[tuple, list[str]] = defaultdict(list)
    reg_id_groups: dict[str, list[str]] = defaultdict(list)
    for r in report_rows:
        sig_groups[r["dup_sig"]].append(r["safetyreportid"])
        fuzzy_groups[r["fuzzy_sig"]].append(r["safetyreportid"])
        for rid in r["informative_reg_ids"]:
            reg_id_groups[rid].append(r["safetyreportid"])

    exact_edges = [(g[0], x) for g in sig_groups.values() if len(g) > 1 for x in g[1:]]
    reg_edges = [(g[0], x) for g in reg_id_groups.values() if len(g) > 1 for x in g[1:]]
    fuzzy_edges = [(g[0], x) for g in fuzzy_groups.values() if len(g) > 1 for x in g[1:]]

    exact_root, dup_clusters = build_union_find_clusters(sids, exact_edges)
    reg_root, reg_clusters = build_union_find_clusters(sids, reg_edges)
    comb_root, comb_clusters = build_union_find_clusters(sids, exact_edges + reg_edges)
    fuzzy_root, fuzzy_clusters = build_union_find_clusters(sids, fuzzy_edges)

    n_dup_clusters = len(dup_clusters)
    n_dup_reports = sum(len(c) for c in dup_clusters)
    n_dup_excess = sum(len(c) - 1 for c in dup_clusters)

    n_reg_clusters = len(reg_clusters)
    n_reg_reports = sum(len(c) for c in reg_clusters)
    n_reg_excess = sum(len(c) - 1 for c in reg_clusters)

    n_comb_clusters = len(comb_clusters)
    n_comb_reports = sum(len(c) for c in comb_clusters)
    n_comb_excess = sum(len(c) - 1 for c in comb_clusters)

    n_fuzzy_clusters = len(fuzzy_clusters)
    n_fuzzy_reports = sum(len(c) for c in fuzzy_clusters)
    n_fuzzy_excess = sum(len(c) - 1 for c in fuzzy_clusters)

    us_sub = [r for r in report_rows if r["is_us"]]
    nus_sub = [r for r in report_rows if not r["is_us"]]
    spont_sub = [r for r in report_rows if r["is_spontaneous"]]

    # 1. SNAPSHOT SUMMARY CSV
    snap_rows: list[dict] = []

    def add_snap(section: str, metric: str, value: object, denom: object = "", pct: object = "", note: str = ""):
        snap_rows.append({
            "section": section,
            "metric": metric,
            "value": value,
            "denominator": denom,
            "pct": pct,
            "note": note,
        })

    add_snap("snapshot_metadata", "openfda_event_last_updated", event_meta.get("last_updated", ""), note="Live OpenFDA drug/event.json snapshot")
    add_snap("snapshot_metadata", "openfda_label_last_updated", label_meta.get("last_updated", ""), note="Live OpenFDA drug/label.json snapshot")
    add_snap("snapshot_metadata", "beyfortus_label_effective_time", label_rec.get("effective_time", ""), note=f"set_id={label_rec.get('set_id')}; version={label_rec.get('version')}")
    add_snap("snapshot_metadata", "receivedate_min", min(r["receivedate"] for r in report_rows if r["receivedate"]))
    add_snap("snapshot_metadata", "receivedate_max", max(r["receivedate"] for r in report_rows if r["receivedate"]))
    add_snap("snapshot_metadata", "receiptdate_min", min(r["receiptdate"] for r in report_rows if r["receiptdate"]))
    add_snap("snapshot_metadata", "receiptdate_max", max(r["receiptdate"] for r in report_rows if r["receiptdate"]))
    add_snap("snapshot_metadata", "transmissiondate_min", min(r["transmissiondate"] for r in report_rows if r["transmissiondate"]))
    add_snap("snapshot_metadata", "transmissiondate_max", max(r["transmissiondate"] for r in report_rows if r["transmissiondate"]))
    add_snap("snapshot_metadata", "total_unique_reports", n_total, n_total, "100.00", "1:1 unique safetyreportid in OpenFDA JSON")
    add_snap("snapshot_metadata", "total_nirsevimab_drug_entries", len(nirs_drug_entries), note=f"{sum(1 for r in report_rows if r['n_nirs_entries'] > 1)} reports contain >=2 nirsevimab drug entries")
    n_dup_pt_rep = sum(1 for r in report_rows if r["has_dup_pt_within_report"])
    add_snap("snapshot_metadata", "reports_with_duplicate_pt_entries", n_dup_pt_rep, n_total, f"{100.0 * n_dup_pt_rep / n_total:.2f}", "Deduplicated to report-level PT presence")

    max_adult_age_yr = max(
        (r["age_days"] / 365.25 for r in report_rows if r["age_stratum"] == "adult_ge18y" and r["age_days"] is not None),
        default=0.0,
    )
    add_snap("snapshot_metadata", "max_numeric_adult_age_years", f"{max_adult_age_yr:.0f}", note="Verified maximum numeric adult age (safetyreportid 24880947 = 91 y; 25277943 = 84 y)")

    for label, cnt in clause_counts.items():
        missed = n_total - cnt
        add_snap("query_field_recall", label, cnt, n_total, f"{100.0 * cnt / n_total:.2f}", f"Misses {missed} reports vs full union")
    add_snap("query_field_recall", "full_union_query", n_total, n_total, "100.00", "Union of medicinalproduct, activesubstancename, and openfda SPL fields")

    # Report type & seriousness & literal expedite criteria
    rt_counts = Counter(r["reporttype"] for r in report_rows)
    for rt_code in ("1", "2", "3"):
        c = rt_counts[rt_code]
        add_snap("report_type_composition", f"reporttype_{rt_code}", c, n_total, f"{100.0 * c / n_total:.2f}", REPORTTYPE_LABELS[rt_code])

    ser_counts = Counter(r["serious_status"] for r in report_rows)
    add_snap("seriousness_composition", "serious_1", ser_counts["serious"], n_total, f"{100.0 * ser_counts['serious'] / n_total:.2f}", "serious=1 (serious)")
    add_snap("seriousness_composition", "non_serious_2", ser_counts["non_serious"], n_total, f"{100.0 * ser_counts['non_serious'] / n_total:.2f}", "serious=2 (explicitly non-serious)")
    unk_ser_ids = ",".join(r["safetyreportid"] for r in report_rows if r["serious_status"] == "unknown")
    add_snap("seriousness_composition", "serious_unknown_missing", ser_counts["unknown"], n_total, f"{100.0 * ser_counts['unknown'] / n_total:.2f}", f"Preserved separately (safetyreportid {unk_ser_ids})")

    for scope_lbl, sub in [("all", report_rows), ("us", us_sub), ("nonus", nus_sub)]:
        fe_c = Counter(r["fulfillexpeditecriteria"] for r in sub)
        for fe_code, fe_note in [
            ("1", "fulfillexpeditecriteria=1 (Yes per OpenFDA drugevent.yaml)"),
            ("2", "fulfillexpeditecriteria=2 (No per OpenFDA drugevent.yaml)"),
            ("3", "fulfillexpeditecriteria=3 (undocumented in drugevent.yaml; all US, missing companynumb & occurcountry)"),
        ]:
            c = fe_c[fe_code]
            add_snap("expedite_criteria_literal", f"{scope_lbl}_fulfillexpeditecriteria_{fe_code}", c, len(sub), f"{100.0 * c / len(sub):.2f}", fe_note)

    # Country attribution
    psc_counts = Counter(r["primarysourcecountry"] for r in report_rows)
    for cc, cnt in psc_counts.most_common(12):
        note = "Literal OpenFDA primarysourcecountry=EU value" if cc == "EU" else f"primarysourcecountry={cc}"
        add_snap("country_attribution_psc", f"psc_{cc}", cnt, n_total, f"{100.0 * cnt / n_total:.2f}", note)
    both_pop = [r for r in report_rows if r["primarysourcecountry"] != "MISSING" and r["occurcountry"] != "MISSING"]
    mism_geo = [r for r in both_pop if r["primarysourcecountry"] != r["occurcountry"]]
    add_snap("country_attribution_concordance", "psc_and_occurcountry_both_populated", len(both_pop), n_total, f"{100.0 * len(both_pop) / n_total:.2f}", f"{len(both_pop) - len(mism_geo)}/{len(both_pop)} concordant; {len(mism_geo)} mismatch ({','.join(r['safetyreportid'] + ':' + r['primarysourcecountry'] + '/' + r['occurcountry'] for r in mism_geo)})")

    # Version progression & duplicate-linkage sensitivity
    ver_counts = Counter(r["safetyreportversion"] for r in report_rows)
    for v in sorted(ver_counts):
        add_snap("case_version_handling", f"safetyreportversion_v{v}", ver_counts[v], n_total, f"{100.0 * ver_counts[v] / n_total:.2f}")
    n_followup = sum(1 for r in report_rows if r["safetyreportversion"] >= 2)
    add_snap("case_version_handling", "followup_versions_v2_plus", n_followup, n_total, f"{100.0 * n_followup / n_total:.2f}", "OpenFDA retains latest version per safetyreportid")
    add_snap("case_version_handling", "exact_signature_near_duplicate_clusters", n_dup_clusters, note=f"Sensitivity screen: {n_dup_reports} reports ({n_dup_excess} excess; {100.0 * n_dup_excess / n_total:.2f}%)")
    add_snap("case_version_handling", "exact_signature_near_duplicate_excess_reports", n_dup_excess, n_total, f"{100.0 * n_dup_excess / n_total:.2f}", "Same primarysourcecountry, receivedate, age/unit/group, sex, serious, and PT set")
    add_snap("case_version_handling", "informative_reg_id_clusters", n_reg_clusters, note=f"Sensitivity screen via shared companynumb/duplicatenumb excl. GLOBAL LP tags: {n_reg_reports} reports ({n_reg_excess} excess; {100.0 * n_reg_excess / n_total:.2f}%)")
    add_snap("case_version_handling", "informative_reg_id_excess_reports", n_reg_excess, n_total, f"{100.0 * n_reg_excess / n_total:.2f}", "Captures resubmissions/cross-sender pairs across differing receivedates")
    add_snap("case_version_handling", "combined_exact_or_reg_id_clusters", n_comb_clusters, note=f"Union of exact-signature and informative reg-ID screens: {n_comb_reports} reports ({n_comb_excess} excess; {100.0 * n_comb_excess / n_total:.2f}%)")
    add_snap("case_version_handling", "combined_exact_or_reg_id_excess_reports", n_comb_excess, n_total, f"{100.0 * n_comb_excess / n_total:.2f}", "Combined exact-signature or informative regulatory-identifier sensitivity")
    add_snap("case_version_handling", "date_agnostic_fuzzy_clusters", n_fuzzy_clusters, note=f"Broader date-agnostic exact-demographic/PT screen (not a demonstrated upper bound): {n_fuzzy_reports} reports ({n_fuzzy_excess} excess; {100.0 * n_fuzzy_excess / n_total:.2f}%)")
    add_snap("case_version_handling", "date_agnostic_fuzzy_excess_reports", n_fuzzy_excess, n_total, f"{100.0 * n_fuzzy_excess / n_total:.2f}", "Broader date-agnostic screen lacking a demonstrated upper bound; may merge distinct single-PT reports")

    # Numeric age strata include coarse zero-coded ages in their reported units.
    stratum_counts = Counter(r["age_stratum"] for r in report_rows)
    for st_key, st_note in [
        ("neonate_0_27d", "0 to <28 days (ICH E11 Neonate; excluding 0-year coded reports)"),
        ("infant_28d_12m", "28 days to <=12 months (365.25 days)"),
        ("age_gt12m_24m", ">12 to <=24 months (730.5 days; age at event alone cannot establish RSV season at dosing)"),
        ("age_zero_decades_ambiguous_lt10y", "Zero decades, age less than 10 years"),
        ("age_zero_months_ambiguous_lt1m", "Zero months, age less than one month"),
        ("age_zero_years_ambiguous_lt1y", "Coded as patientonsetage=0 with unit=801 (Years); ambiguous <12m"),
        ("child_adolescent_gt24m_lt18y", ">24 months to <18 years (age-at-event flag; cannot establish age at dosing)"),
        ("adult_ge18y", f">=18 years (chosen operational cutoff; age-at-event flag up to {max_adult_age_yr:.0f} years)"),
    ]:
        c = stratum_counts[st_key]
        add_snap("numeric_age_strata", st_key, c, n_total, f"{100.0 * c / n_total:.2f}", st_note)

    # Completely missing age partition & 2025Q2 Syringe issue source-country breakdown
    cm_rows = [r for r in report_rows if r["age_tier"] == "completely_missing"]
    cm_dev = sum(1 for r in cm_rows if r["has_dev_stor_qual"])
    add_snap("missing_age_composition", "completely_missing_with_storage_device_quality_pt", cm_dev, len(cm_rows), f"{100.0 * cm_dev / len(cm_rows):.2f}", "Product-storage/syringe/device/quality PT present (alone does not establish absence of exposure)")
    add_snap("missing_age_composition", "completely_missing_without_storage_device_quality_pt", len(cm_rows) - cm_dev, len(cm_rows), f"{100.0 * (len(cm_rows) - cm_dev) / len(cm_rows):.2f}", "Other reports lacking age fields")
    q2_syr = [r for r in cm_rows if r["year_quarter"] == "2025Q2" and "Syringe issue" in r["pts"]]
    q2_syr_cc = Counter(r["primarysourcecountry"] for r in q2_syr)
    q2_syr_detail = ", ".join(f"{k}={v}" for k, v in sorted(q2_syr_cc.items(), key=lambda kv: (-kv[1], kv[0])))
    add_snap("missing_age_composition", "q2_2025_missing_age_syringe_issue_reports", len(q2_syr), sum(1 for r in cm_rows if r["year_quarter"] == "2025Q2"), f"{100.0 * len(q2_syr) / sum(1 for r in cm_rows if r['year_quarter'] == '2025Q2'):.2f}", f"All qualification=5, fe=2, serious=2; primarysourcecountry: {q2_syr_detail}")

    # Selected error-PT composition & non-US marker/hospitalization co-reporting
    for p_pt in POTENTIAL_INTERCEPTED_ERROR_PTS:
        p_cnt = sum(1 for r in report_rows if p_pt in r["pts"])
        add_snap("selected_error_pt_composition", f"potential_or_intercepted__{re.sub(r'[^a-z0-9]+', '_', p_pt.lower()).strip('_')}", p_cnt, sum(1 for r in report_rows if r["has_med_err"]), f"{100.0 * p_cnt / sum(1 for r in report_rows if r['has_med_err']):.2f}", f"Included inside selected error-PT stratum ({p_pt})")
    nus_noerr_mpos = [r for r in nus_sub if (not r["has_med_err"]) and r["has_rsv_loe"]]
    nus_noerr_mpos_hosp = sum(1 for r in nus_noerr_mpos if r["hosp"])
    add_snap("selected_error_pt_composition", "nonus_no_error_pt_marker_present_total", len(nus_noerr_mpos), sum(1 for r in nus_sub if not r["has_med_err"]), f"{100.0 * len(nus_noerr_mpos) / sum(1 for r in nus_sub if not r['has_med_err']):.2f}", "Non-US reports without a selected error PT carrying a composite RSV/LOE/LRTI marker PT")
    add_snap("selected_error_pt_composition", "nonus_no_error_pt_marker_present_with_hospitalization", nus_noerr_mpos_hosp, len(nus_noerr_mpos), f"{100.0 * nus_noerr_mpos_hosp / len(nus_noerr_mpos):.2f}", "Hospitalization flag co-reported separately; marker PT does not establish breakthrough RSV or reason for admission")

    # Age-at-event >24m/adult flag breakdown & agegroup_only Child (3)
    older_rows = [r for r in report_rows if r["is_older_age_at_event_gt24m_or_adult"]]
    older_err = sum(1 for r in older_rows if r["has_med_err"])
    us_older_rows = [r for r in older_rows if r["is_us"]]
    us_older_err = sum(1 for r in us_older_rows if r["has_med_err"])
    add_snap("older_age_at_event_flags", "total_gt24m_or_adult_age_at_event", len(older_rows), n_total, f"{100.0 * len(older_rows) / n_total:.2f}", f"US={len(us_older_rows)}, Non-US={len(older_rows) - len(us_older_rows)}; age at event cannot establish age at dosing")
    add_snap("older_age_at_event_flags", "older_flag_with_selected_error_pt", older_err, len(older_rows), f"{100.0 * older_err / len(older_rows):.2f}", "Selected medication/administration error PT co-reported (overall)")
    add_snap("older_age_at_event_flags", "older_flag_without_selected_error_pt", len(older_rows) - older_err, len(older_rows), f"{100.0 * (len(older_rows) - older_err) / len(older_rows):.2f}", "Includes pregnancy exposure, occupational syringe injury, and non-error reports")
    add_snap("older_age_at_event_flags", "us_older_flag_with_selected_error_pt", us_older_err, len(us_older_rows), f"{100.0 * us_older_err / len(us_older_rows):.2f}", "US age-at-event >24m/adult flags with a selected error PT")
    ag3_rows = [r for r in report_rows if r["age_tier"] == "agegroup_only" and r["age_group"] == "3"]
    add_snap("older_age_at_event_flags", "agegroup_only_child_3_ambiguous_boundary", len(ag3_rows), n_total, f"{100.0 * len(ag3_rows) / n_total:.2f}", "ICH E2B Child (2-11 y) spans FDA 24-month boundary; excluded from both <=24m and >24m flags")

    # RSV / LOE / nonspecific LRTI marker decomposition & HHE / Apnoea lag sensitivity
    n_rsv_spec = sum(1 for r in report_rows if r["has_rsv_specific"])
    n_loe_no_rsv = sum(1 for r in report_rows if r["has_loe_without_rsv"])
    n_lrti_only = sum(1 for r in report_rows if r["has_nonspec_lrti_only"])
    n_comp_pos = sum(1 for r in report_rows if r["has_rsv_loe"])
    add_snap("rsv_loe_lrti_markers", "composite_marker_present", n_comp_pos, n_total, f"{100.0 * n_comp_pos / n_total:.2f}", "Any RSV-specific, lack-of-effect, or nonspecific LRTI PT present")
    add_snap("rsv_loe_lrti_markers", "rsv_specific_pt_present", n_rsv_spec, n_total, f"{100.0 * n_rsv_spec / n_total:.2f}", "Dictionary RSV-specific PT present")
    add_snap("rsv_loe_lrti_markers", "loe_pt_without_rsv_specific", n_loe_no_rsv, n_total, f"{100.0 * n_loe_no_rsv / n_total:.2f}", "Lack-of-effect PT without RSV-specific PT")
    add_snap("rsv_loe_lrti_markers", "nonspec_lrti_pt_only", n_lrti_only, n_total, f"{100.0 * n_lrti_only / n_total:.2f}", "Nonspecific bronchiolitis/LRTI PT without RSV-specific or LOE PT")
    add_snap("rsv_loe_lrti_markers", "composite_marker_absent", n_total - n_comp_pos, n_total, f"{100.0 * (n_total - n_comp_pos) / n_total:.2f}", "No composite RSV/LOE/LRTI marker PT present")

    t3b_mneg = [r for r in report_rows if r["has_tier3b_sec51_plus_t1"] and not r["has_rsv_loe"]]
    hhe_all_rows = [r for r in report_rows if "Hypotonic-hyporesponsive episode" in r["pts"]]
    hhe_t3b_mneg = [r for r in t3b_mneg if "Hypotonic-hyporesponsive episode" in r["pts"]]
    add_snap("marker_absent_tier3b_coreports", "hhe_all_faers_with_ped_vax", sum(1 for r in hhe_all_rows if r["has_ped_vax"]), len(hhe_all_rows), f"{100.0 * sum(1 for r in hhe_all_rows if r['has_ped_vax']) / len(hhe_all_rows):.2f}", "Pediatric-eligible vaccine co-listing among all FAERS HHE reports")
    add_snap("marker_absent_tier3b_coreports", "hhe_within_tier3b_marker_absent_with_ped_vax", sum(1 for r in hhe_t3b_mneg if r["has_ped_vax"]), len(hhe_t3b_mneg), f"{100.0 * sum(1 for r in hhe_t3b_mneg if r['has_ped_vax']) / len(hhe_t3b_mneg):.2f}", f"Among {len(t3b_mneg)} marker-absent Tier 3B reports, {len(hhe_t3b_mneg)} included HHE (both co-listed pediatric-eligible vaccines)")

    # Apnoea marker-absent start-to-initial-receive median lag sensitivity (lexicographically smallest ID per component)
    def _dedup_min_id(sub: list[dict], rmap: dict[str, str]) -> list[dict]:
        seen: dict[str, dict] = {}
        for rec in sorted(sub, key=lambda x: x["safetyreportid"]):
            rt = rmap[rec["safetyreportid"]]
            if rt not in seen:
                seen[rt] = rec
        return list(seen.values())

    apn_mneg_all = [r for r in report_rows if bool(r["pts"] & {"Apnoea", "Infantile apnoea"}) and not r["has_rsv_loe"]]
    for lag_lbl, lag_sub in [
        ("apnoea_marker_absent_lag_raw_ids", apn_mneg_all),
        ("apnoea_marker_absent_lag_reg_id_reps", _dedup_min_id(apn_mneg_all, reg_root)),
        ("apnoea_marker_absent_lag_combined_reps", _dedup_min_id(apn_mneg_all, comb_root)),
        ("apnoea_marker_absent_lag_spontaneous_only", [r for r in apn_mneg_all if r["is_spontaneous"]]),
    ]:
        lvals = [r["dur_start_to_init"] for r in lag_sub if r["dur_start_to_init"] is not None]
        lm, lc, ls = median_iqr_str(lvals, len(lag_sub))
        add_snap("apnoea_lag_sensitivity", lag_lbl, lm, len(lag_sub), f"{100.0 * lc / len(lag_sub):.2f}", ls)

    # Vaccine co-listing start-date overlap audit (both all-report and non-adult denominators)
    for geo_lbl, sub in [("us", us_sub), ("nonus", nus_sub)]:
        na_sub = [r for r in sub if not r["is_adult_ge18"]]
        pv_sub = [r for r in sub if r["has_ped_vax"]]
        dc = Counter(r["ped_vax_date_status"] for r in pv_sub)
        add_snap("vaccine_date_overlap", f"{geo_lbl}_ped_vax_colisted_all_geo_denom", len(pv_sub), len(sub), f"{100.0 * len(pv_sub) / len(sub):.2f}", "Numerator excludes adult-flagged reports; denominator = all geographic reports (incl. adult-flagged)")
        add_snap("vaccine_date_overlap", f"{geo_lbl}_ped_vax_colisted_nonadult_denom", len(pv_sub), len(na_sub), f"{100.0 * len(pv_sub) / len(na_sub):.2f}", "Denominator = reports without an adult flag (incl. unknown ages)")
        add_snap("vaccine_date_overlap", f"{geo_lbl}_ped_vax_matching_complete_start_dates", dc["same_day_match"], len(pv_sub), f"{100.0 * dc['same_day_match'] / len(pv_sub):.2f}" if pv_sub else "0.00", "Matching complete YYYYMMDD recorded drugstartdate for nirsevimab and flagged vaccine")
        add_snap("vaccine_date_overlap", f"{geo_lbl}_ped_vax_non_matching_complete_date", dc["documented_non_matching"], len(pv_sub), f"{100.0 * dc['documented_non_matching'] / len(pv_sub):.2f}" if pv_sub else "0.00", "Complete non-matching recorded start dates")
        add_snap("vaccine_date_overlap", f"{geo_lbl}_ped_vax_missing_comparable_dates", dc["missing_comparable_dates"], len(pv_sub), f"{100.0 * dc['missing_comparable_dates'] / len(pv_sub):.2f}" if pv_sub else "0.00", "Lacking comparable complete start dates")

    # Analytic cohort denominators (strictly nested progressive filters + explicit alternatives)
    cohort_defs = [
        ("cohort_all_reports", n_total, "All OpenFDA FAERS reports mentioning nirsevimab (2023Q4-2026Q3)"),
        ("cohort_spontaneous_only_rt1", len(spont_sub), "Spontaneous reports only (reporttype=1; excludes 36 study & 2 other)"),
        ("cohort_suspect_only", sum(1 for r in report_rows if r["is_suspect"]), "Nested Filter 1: Nirsevimab drugcharacterization=1 (PS/SS merged in OpenFDA)"),
        ("cohort_suspect_and_recovered_pediatric_le24m", sum(1 for r in report_rows if r["is_suspect"] and r["in_recovered_pediatric_24m"]), "Nested Filter 2: Suspect-only AND (numeric <=24m incl. 0y OR agegroup-only 1/2)"),
        ("cohort_suspect_and_numeric_le24m", sum(1 for r in report_rows if r["is_suspect"] and r["in_numeric_only_24m"]), "Nested Filter 3: Suspect-only AND numeric <=24m (incl. 0y)"),
        ("cohort_strict_pos_numeric_suspect_le24m", sum(1 for r in report_rows if r["is_suspect"] and r["in_positive_numeric_24m"]), "Nested Filter 4: Suspect-only AND strictly positive numeric >0 to <=24m"),
        ("cohort_recovered_pediatric_le24m", sum(1 for r in report_rows if r["in_recovered_pediatric_24m"]), "Alternative (all roles): Numeric <=24m (incl. 0y) OR agegroup-only Neonate (1)/Infant (2)"),
        ("cohort_numeric_only_le24m", sum(1 for r in report_rows if r["in_numeric_only_24m"]), "Alternative (all roles): Numeric patientonsetage <=24m (incl. 0y)"),
        ("cohort_touffaha_window_suspect_num_le24m", sum(1 for r in report_rows if r["in_touffaha_window"] and r["is_suspect"] and r["in_numeric_only_24m"]), "Retrospective initial-receipt subset (receivedate <=2025-03-31, suspect-only, numeric <=24m)"),
    ]
    for ck, cv, cnote in cohort_defs:
        add_snap("analytic_cohort_denominators", ck, cv, n_total, f"{100.0 * cv / n_total:.2f}", cnote)

    # Product role handling
    role_counts = Counter(r["role_cat"] for r in report_rows)
    for rc in ["sole_suspect", "co_suspect", "concomitant_only", "interacting_only", "not_administered"]:
        c = role_counts[rc]
        add_snap("product_role_handling", rc, c, n_total, f"{100.0 * c / n_total:.2f}", ROLE_LABELS[rc])
    n_susp = sum(1 for r in report_rows if r["is_suspect"])
    add_snap("product_role_handling", "any_suspect_drugcharacterization_1", n_susp, n_total, f"{100.0 * n_susp / n_total:.2f}", "OpenFDA merges raw FAERS PS and SS into drugcharacterization=1")

    # Geographic field completeness & sex/weight
    n_occ_miss = sum(1 for r in report_rows if r["occurcountry"] == "MISSING")
    n_psc_miss = sum(1 for r in report_rows if r["primarysourcecountry"] == "MISSING")
    add_snap("field_completeness", "occurcountry_missing", n_occ_miss, n_total, f"{100.0 * n_occ_miss / n_total:.2f}", "vs primarysourcecountry missing=0")
    add_snap("field_completeness", "primarysourcecountry_missing", n_psc_miss, n_total, f"{100.0 * n_psc_miss / n_total:.2f}")
    n_sex = sum(1 for r in report_rows if r["has_sex"])
    n_wt = sum(1 for r in report_rows if r["has_weight"])
    add_snap("field_completeness", "patientsex_known_male_or_female", n_sex, n_total, f"{100.0 * n_sex / n_total:.2f}")
    add_snap("field_completeness", "patientweight_present", n_wt, n_total, f"{100.0 * n_wt / n_total:.2f}", "Weight-based dosing threshold (<5 kg vs >=5 kg) missing in remaining reports")

    # Administrative durations (never onset)
    d_init = [r["dur_start_to_init"] for r in report_rows if r["dur_start_to_init"] is not None]
    d_lat = [r["dur_start_to_latest"] for r in report_rows if r["dur_start_to_latest"] is not None]
    d_stop = [r["dur_start_to_stop"] for r in report_rows if r["dur_start_to_stop"] is not None]
    pos_stop_rows = [(r["safetyreportid"], r["dur_start_to_stop"]) for r in report_rows if r["dur_start_to_stop"] is not None and r["dur_start_to_stop"] > 0]
    m1, c1, s1 = median_iqr_str(d_init, n_total)
    m2, c2, s2 = median_iqr_str(d_lat, n_total)
    m3, c3, s3 = median_iqr_str(d_stop, n_total)
    add_snap("duration_reporting", "median_start_to_initial_receive_days", m1, n_total, f"{100.0 * c1 / n_total:.2f}", f"Median start-to-initial-receive duration: {s1} (not onset)")
    add_snap("duration_reporting", "median_start_to_latest_receipt_days", m2, n_total, f"{100.0 * c2 / n_total:.2f}", f"Median start-to-latest-receipt duration: {s2} (not onset)")
    add_snap("duration_reporting", "median_start_to_stop_days", m3, n_total, f"{100.0 * c3 / n_total:.2f}", f"Median recorded start-to-stop interval: {s3} ({len(pos_stop_rows)}/{c3} positive; matching dates alone establish neither injection count nor route)")
    add_snap("duration_reporting", "start_to_stop_positive_intervals_n", len(pos_stop_rows), c3, f"{100.0 * len(pos_stop_rows) / c3:.2f}" if c3 else "0.00", f"Positive report-level start-to-stop intervals: {', '.join(f'{sid}:{d}d' for sid, d in sorted(pos_stop_rows))}")

    # Retrospective initial-receipt historical window comparison
    tw_all = [r for r in report_rows if r["in_touffaha_window"]]
    tw_filt = [r for r in tw_all if r["is_suspect"] and r["in_numeric_only_24m"]]
    tw_all_post_rcpt = sum(1 for r in tw_all if r["receipt_after_20250331"])
    tw_filt_post_rcpt = sum(1 for r in tw_filt if r["receipt_after_20250331"])
    add_snap("historical_window_comparison", "received_through_2025_03_31_all", len(tw_all), n_total, f"{100.0 * len(tw_all) / n_total:.2f}", f"Retrospective initial-receipt subset (receivedate<=2025-03-31); {tw_all_post_rcpt}/{len(tw_all)} had latest receiptdate>2025-03-31")
    add_snap("historical_window_comparison", "received_through_2025_03_31_suspect_numeric_le24m", len(tw_filt), n_total, f"{100.0 * len(tw_filt) / n_total:.2f}", f"Retrospective initial-receipt subset; {tw_filt_post_rcpt}/{len(tw_filt)} had latest receiptdate>2025-03-31 (not a frozen Mar 2025 extract)")
    add_snap("historical_window_comparison", "received_through_2025_03_31_suspect_num_le24m_post_mar2025_receipt", tw_filt_post_rcpt, len(tw_filt), f"{100.0 * tw_filt_post_rcpt / len(tw_filt):.2f}", "Share of 667 historical-window initial-receipt records updated after 2025-03-31")
    add_snap("historical_window_comparison", "post_2025_03_31_incremental_reports", n_total - len(tw_all), n_total, f"{100.0 * (n_total - len(tw_all)) / n_total:.2f}", "Initial receivedate in 2025Q2-2026Q3")

    write_csv(
        BASE_DIR / "faers_nirsevimab_snapshot_summary.csv",
        ["section", "metric", "value", "denominator", "pct", "note"],
        snap_rows,
    )

    # 2. AGE COMPLETENESS & CODING AUDIT CSV
    age_rows: list[dict] = []

    def summarize_age_stratum(dimension: str, stratum: str, subset: list[dict], ref_subset: list[dict] | None = None):
        n = len(subset)
        n_num = sum(1 for r in subset if r["age_tier"] == "numeric_age")
        n_ag = sum(1 for r in subset if r["age_tier"] == "agegroup_only")
        n_miss = sum(1 for r in subset if r["age_tier"] == "completely_missing")
        n_miss_num = n_ag + n_miss
        n_neo = sum(1 for r in subset if r["age_stratum"] == "neonate_0_27d")
        n_inf = sum(1 for r in subset if r["age_stratum"] == "infant_28d_12m")
        n_gt12 = sum(1 for r in subset if r["age_stratum"] == "age_gt12m_24m")
        n_zero_yr = sum(1 for r in subset if r["is_age_zero_years"])
        n_older = sum(1 for r in subset if r["is_older_age_at_event_gt24m_or_adult"])
        n_rec_ped = sum(1 for r in subset if r["in_recovered_pediatric_24m"])
        lo_num, hi_num = wilson_ci(n_num, n)
        lo_ag, hi_ag = wilson_ci(n_ag, n)
        lo_miss, hi_miss = wilson_ci(n_miss, n)
        or_miss, ci_str, p_miss = ("", "", "")
        if ref_subset is not None and n > 0 and len(ref_subset) > 0:
            rm = sum(1 for r in ref_subset if r["age_tier"] == "completely_missing")
            orv, lov, hiv, pv = fisher_or_ci(n_miss, n - n_miss, rm, len(ref_subset) - rm)
            or_miss = fmt_or_bound(orv)
            ci_str = f"{fmt_or_bound(lov)}–{fmt_or_bound(hiv)}"
            p_miss = f"{pv:.3e}"
        age_rows.append({
            "dimension": dimension,
            "stratum": stratum,
            "n_reports": n,
            "numeric_age_n": n_num,
            "numeric_age_pct": f"{100.0 * n_num / n:.2f}" if n else "0.00",
            "numeric_age_ci95": f"{lo_num:.2f}–{hi_num:.2f}",
            "agegroup_only_n": n_ag,
            "agegroup_only_pct": f"{100.0 * n_ag / n:.2f}" if n else "0.00",
            "agegroup_only_ci95": f"{lo_ag:.2f}–{hi_ag:.2f}",
            "completely_missing_n": n_miss,
            "completely_missing_pct": f"{100.0 * n_miss / n:.2f}" if n else "0.00",
            "completely_missing_ci95": f"{lo_miss:.2f}–{hi_miss:.2f}",
            "missing_numeric_total_n": n_miss_num,
            "missing_numeric_total_pct": f"{100.0 * n_miss_num / n:.2f}" if n else "0.00",
            "neonate_0_27d_n": n_neo,
            "infant_28d_12m_n": n_inf,
            "age_gt12m_24m_n": n_gt12,
            "age_zero_years_n": n_zero_yr,
            "age_at_event_gt24m_or_adult_n": n_older,
            "recovered_pediatric_le24m_n": n_rec_ped,
            "sample_or_completely_missing_vs_ref": or_miss,
            "conditional_exact_ci95": ci_str,
            "nominal_fisher_p_two_sided": p_miss,
        })

    summarize_age_stratum("overall", "All FAERS reports mentioning nirsevimab", report_rows)
    summarize_age_stratum("sensitivity", "Spontaneous only (reporttype=1)", spont_sub)
    summarize_age_stratum("geography_psc", "US (primarysourcecountry=US)", us_sub, ref_subset=nus_sub)
    summarize_age_stratum("geography_psc", "Non-US (primarysourcecountry!=US)", nus_sub)

    occ_us = [r for r in report_rows if r["occurcountry"] == "US"]
    occ_nus = [r for r in report_rows if r["occurcountry"] not in ("US", "MISSING")]
    occ_miss = [r for r in report_rows if r["occurcountry"] == "MISSING"]
    summarize_age_stratum("geography_occurcountry", "US (occurcountry=US)", occ_us, ref_subset=occ_nus)
    summarize_age_stratum("geography_occurcountry", "Non-US known (occurcountry!=US, non-missing)", occ_nus)
    summarize_age_stratum("geography_occurcountry", "Missing occurcountry", occ_miss, ref_subset=occ_nus)

    # US literal fulfillexpeditecriteria sub-strata
    us_fe3 = [r for r in us_sub if r["fulfillexpeditecriteria"] == "3"]
    us_fe2 = [r for r in us_sub if r["fulfillexpeditecriteria"] == "2"]
    us_fe1 = [r for r in us_sub if r["fulfillexpeditecriteria"] == "1"]
    summarize_age_stratum("us_expedite_code", "US: fulfillexpeditecriteria=3 (no companynumb)", us_fe3)
    summarize_age_stratum("us_expedite_code", "US: fulfillexpeditecriteria=2 (non-expedited)", us_fe2, ref_subset=us_fe3)
    summarize_age_stratum("us_expedite_code", "US: fulfillexpeditecriteria=1 (expedited)", us_fe1, ref_subset=us_fe3)

    # Preserve unknown seriousness separately (serious=1 vs explicit serious=2; unknown n=1 separate)
    ser_sub = [r for r in report_rows if r["serious_status"] == "serious"]
    nser_sub = [r for r in report_rows if r["serious_status"] == "non_serious"]
    unkser_sub = [r for r in report_rows if r["serious_status"] == "unknown"]
    summarize_age_stratum("seriousness", "Serious (serious=1)", ser_sub, ref_subset=nser_sub)
    summarize_age_stratum("seriousness", "Non-serious (serious=2)", nser_sub)
    if unkser_sub:
        summarize_age_stratum("seriousness", "Unknown seriousness (missing serious field)", unkser_sub, ref_subset=nser_sub)

    err_sub = [r for r in report_rows if r["has_med_err"]]
    noerr_sub = [r for r in report_rows if not r["has_med_err"]]
    summarize_age_stratum("report_category", "Reports with a selected error PT", err_sub, ref_subset=noerr_sub)
    summarize_age_stratum("report_category", "Reports without a selected error PT", noerr_sub)

    phys_sub = [r for r in report_rows if r["qualification"] == "1"]
    for qcode in ["1", "3", "2", "5", "MISSING"]:
        qsub = [r for r in report_rows if r["qualification"] == qcode]
        if qsub:
            summarize_age_stratum("reporter_qualification", QUAL_LABELS[qcode], qsub, ref_subset=(None if qcode == "1" else phys_sub))

    s1_sub = [r for r in report_rows if r["season"] == "2023-2024"]
    for seas in ["2023-2024", "2024-2025", "2025-2026"]:
        ssub = [r for r in report_rows if r["season"] == seas]
        summarize_age_stratum("rsv_season", seas, ssub, ref_subset=(None if seas == "2023-2024" else s1_sub))

    num_sub = [r for r in report_rows if r["age_tier"] == "numeric_age"]
    for ucode in sorted(UNIT_LABELS, reverse=True):
        us_u = [r for r in num_sub if r["age_unit"] == ucode]
        if us_u:
            summarize_age_stratum("ich_e2b_age_unit", UNIT_LABELS[ucode], us_u)

    for ag_code in ["1", "2", "3", "4", "5", "6"]:
        ag_sub = [r for r in report_rows if r["age_tier"] == "agegroup_only" and r["age_group"] == ag_code]
        if ag_sub:
            summarize_age_stratum("agegroup_only_breakdown", f"Agegroup-only: {AGEGROUP_LABELS[ag_code]}", ag_sub)

    write_csv(
        BASE_DIR / "faers_nirsevimab_age_completeness.csv",
        [
            "dimension", "stratum", "n_reports",
            "numeric_age_n", "numeric_age_pct", "numeric_age_ci95",
            "agegroup_only_n", "agegroup_only_pct", "agegroup_only_ci95",
            "completely_missing_n", "completely_missing_pct", "completely_missing_ci95",
            "missing_numeric_total_n", "missing_numeric_total_pct",
            "neonate_0_27d_n", "infant_28d_12m_n", "age_gt12m_24m_n",
            "age_zero_years_n", "age_at_event_gt24m_or_adult_n", "recovered_pediatric_le24m_n",
            "sample_or_completely_missing_vs_ref", "conditional_exact_ci95", "nominal_fisher_p_two_sided",
        ],
        age_rows,
    )

    # 3. US VS NON-US CHANNEL ARCHITECTURE, VACCINE CO-LISTING, AND CONSTANT-ENDPOINT GEOGRAPHIC CONTRASTS CSV
    chan_rows: list[dict] = []

    def add_chan_row(category: str, metric: str, us_pool: list[dict], nus_pool: list[dict], pred, note: str = ""):
        us_k = sum(1 for r in us_pool if pred(r))
        nus_k = sum(1 for r in nus_pool if pred(r))
        us_n, nus_n = len(us_pool), len(nus_pool)
        us_lo, us_hi = wilson_ci(us_k, us_n)
        nus_lo, nus_hi = wilson_ci(nus_k, nus_n)
        orv, lov, hiv, pv = fisher_or_ci(us_k, us_n - us_k, nus_k, nus_n - nus_k)
        p_str = "<1.000e-300" if pv == 0.0 else f"{pv:.3e}"
        chan_rows.append({
            "category": category,
            "metric": metric,
            "us_k": us_k,
            "us_n": us_n,
            "us_pct": f"{100.0 * us_k / us_n:.2f}" if us_n else "0.00",
            "us_ci95": f"{us_lo:.2f}–{us_hi:.2f}",
            "nonus_k": nus_k,
            "nonus_n": nus_n,
            "nonus_pct": f"{100.0 * nus_k / nus_n:.2f}" if nus_n else "0.00",
            "nonus_ci95": f"{nus_lo:.2f}–{nus_hi:.2f}",
            "sample_or_us_vs_nonus": fmt_or_bound(orv),
            "conditional_exact_ci95": f"{fmt_or_bound(lov)}–{fmt_or_bound(hiv)}",
            "nominal_fisher_p_two_sided": p_str,
            "note": note,
        })

    def add_cluster_chan_row(category: str, metric: str, pool: list[dict], pred, root_map: dict[str, str], note: str = ""):
        """Count one linked cluster per geography & eligible stratum (positive if any eligible ID meets pred)."""
        us_cl: dict[str, bool] = defaultdict(bool)
        nus_cl: dict[str, bool] = defaultdict(bool)
        for rec in pool:
            rt = root_map[rec["safetyreportid"]]
            if rec["is_us"]:
                us_cl[rt] = us_cl[rt] or bool(pred(rec))
            else:
                nus_cl[rt] = nus_cl[rt] or bool(pred(rec))
        cross = set(us_cl) & set(nus_cl)
        if cross:
            raise RuntimeError(f"Linked cluster(s) crossed US/Non-US partition: {sorted(cross)}")
        us_k, us_n = sum(us_cl.values()), len(us_cl)
        nus_k, nus_n = sum(nus_cl.values()), len(nus_cl)
        us_lo, us_hi = wilson_ci(us_k, us_n)
        nus_lo, nus_hi = wilson_ci(nus_k, nus_n)
        orv, lov, hiv, pv = fisher_or_ci(us_k, us_n - us_k, nus_k, nus_n - nus_k)
        p_str = "<1.000e-300" if pv == 0.0 else f"{pv:.3e}"
        chan_rows.append({
            "category": category,
            "metric": metric,
            "us_k": us_k,
            "us_n": us_n,
            "us_pct": f"{100.0 * us_k / us_n:.2f}" if us_n else "0.00",
            "us_ci95": f"{us_lo:.2f}–{us_hi:.2f}",
            "nonus_k": nus_k,
            "nonus_n": nus_n,
            "nonus_pct": f"{100.0 * nus_k / nus_n:.2f}" if nus_n else "0.00",
            "nonus_ci95": f"{nus_lo:.2f}–{nus_hi:.2f}",
            "sample_or_us_vs_nonus": fmt_or_bound(orv),
            "conditional_exact_ci95": f"{fmt_or_bound(lov)}–{fmt_or_bound(hiv)}",
            "nominal_fisher_p_two_sided": p_str,
            "note": note,
        })
        return (us_k, us_n, nus_k, nus_n, orv, lov, hiv, pv)

    # Regulatory & composition attributes
    add_chan_row("regulatory_structure", "Spontaneous report (reporttype=1)", us_sub, nus_sub, lambda r: r["is_spontaneous"], "Excludes 36 study (code 2) and 2 other (code 3) reports")
    add_chan_row("regulatory_structure", "Expedited flag (fulfillexpeditecriteria=1)", us_sub, nus_sub, lambda r: r["fulfillexpeditecriteria"] == "1", "Literal OpenFDA drugevent.yaml code 1 = Yes")
    add_chan_row("regulatory_structure", "Non-expedited flag (fulfillexpeditecriteria=2)", us_sub, nus_sub, lambda r: r["fulfillexpeditecriteria"] == "2", "Literal OpenFDA drugevent.yaml code 2 = No")
    add_chan_row("regulatory_structure", "Literal fulfillexpeditecriteria=3 (no companynumb)", us_sub, nus_sub, lambda r: r["fulfillexpeditecriteria"] == "3", "Undocumented code in drugevent.yaml; all 339 US, lacking companynumb & occurcountry")
    add_chan_row("regulatory_structure", "Serious report (serious=1)", us_sub, nus_sub, lambda r: r["serious_status"] == "serious", "Non-US has 1 additional report (25416390) with missing serious field")
    add_chan_row("regulatory_structure", "Explicit non-serious report (serious=2)", us_sub, nus_sub, lambda r: r["serious_status"] == "non_serious")
    add_chan_row("regulatory_structure", "Hospitalization outcome", us_sub, nus_sub, lambda r: r["hosp"])
    add_chan_row("regulatory_structure", "Fatal outcome (seriousnessdeath=1)", us_sub, nus_sub, lambda r: r["death"])
    add_chan_row("regulatory_structure", "Reports with a selected error PT", us_sub, nus_sub, lambda r: r["has_med_err"], "Includes Wrong dose, Incorrect dosage, Incorrect duration, Wrong device, Wrong patient, Product dispensing issue, plus potential/intercepted error terms")
    add_chan_row("regulatory_structure", "Composite RSV/LOE/LRTI marker present", us_sub, nus_sub, lambda r: r["has_rsv_loe"], "RSV-specific (609), LOE without RSV (81), or nonspecific LRTI only (42)")
    add_chan_row("regulatory_structure", "RSV-specific PT present", us_sub, nus_sub, lambda r: r["has_rsv_specific"], "Dictionary RSV-specific PTs only")
    add_chan_row("regulatory_structure", "Age-at-event >24m or Adult flag", us_sub, nus_sub, lambda r: r["is_older_age_at_event_gt24m_or_adult"], "Age at event alone cannot establish age at dosing or off-label administration")
    add_chan_row("regulatory_structure", "Completely missing age", us_sub, nus_sub, lambda r: r["age_tier"] == "completely_missing")
    add_chan_row("regulatory_structure", "Agegroup-only fallback (no numeric age)", us_sub, nus_sub, lambda r: r["age_tier"] == "agegroup_only")
    add_chan_row("regulatory_structure", "Missing occurcountry field", us_sub, nus_sub, lambda r: r["occurcountry"] == "MISSING", "339/373 US missing occurcountry have fulfillexpeditecriteria=3")
    add_chan_row("regulatory_structure", "Consumer/non-HCP reporter (qual=5)", us_sub, nus_sub, lambda r: r["qualification"] == "5")
    add_chan_row("regulatory_structure", "Follow-up version >=2", us_sub, nus_sub, lambda r: r["safetyreportversion"] >= 2)

    # Audited vaccine co-listing & matching recorded start-date overlap (non-adult pediatric-eligible vaccines)
    add_chan_row("vaccine_colisting", "Co-listed pediatric-eligible vaccine (all geographic reports; non-adult numerator)", us_sub, nus_sub, lambda r: r["has_ped_vax"], "Numerator excludes HBIG, Fluzone High-Dose, Shingrix, and >=18y adult-flagged reports; denominator = all geographic reports (incl. 54 US & 3 Non-US adult-flagged)")
    add_chan_row("vaccine_colisting", "Matching complete recorded start dates (pediatric vaccine; all geographic reports)", us_sub, nus_sub, lambda r: r["ped_vax_date_status"] == "same_day_match", "Matching complete YYYYMMDD recorded drugstartdate on nirsevimab and pediatric-eligible vaccine; denominator = all geographic reports")
    add_chan_row("vaccine_colisting", "Co-listed adult/maternal RSV vaccine (Abrysvo/Arexvy/RSVpreF)", us_sub, nus_sub, lambda r: r["has_adult_rsv_vax"])
    add_chan_row("vaccine_colisting", "Co-listed adult-only non-RSV vaccine (HD Fluzone/Shingrix)", us_sub, nus_sub, lambda r: r["has_adult_only_vax"])

    for strata_name, pred, s_note in [
        ("Reports without an adult flag (incl. unknown ages)", lambda r: not r["is_adult_ge18"], "Denominator excludes 54 US and 3 Non-US adult-flagged reports (721 US vs 1,027 Non-US)"),
        ("Without a selected error PT, all reports", lambda r: not r["has_med_err"], "Reports lacking a selected medication/administration error PT"),
        ("Without a selected error PT, serious reports", lambda r: (not r["has_med_err"]) and r["serious"], "Serious reports without a selected error PT"),
        ("Without a selected error PT, age <=24m recovered", lambda r: (not r["has_med_err"]) and r["in_recovered_pediatric_24m"], "Reports without a selected error PT and recovered age <=24m"),
        ("Without a selected error PT, marker-absent (all)", lambda r: (not r["has_med_err"]) and (not r["has_rsv_loe"]), "Removes RSV/LOE/LRTI marker co-reporting"),
        ("Without a selected error PT, marker-absent, 0-<2m (<60.875 d, excl 0y/0 decades)", lambda r: (not r["has_med_err"]) and (not r["has_rsv_loe"]) and within_age_band(r["age_days"], r["zero_span_days"], 0, 60.875), "Descriptive comparison to external non-pooled CANVAS (all surveyed provinces, age at immunization, reported administration: 0-1m 0.16%, 1/614)"),
        ("Without a selected error PT, marker-absent, 2-6m (60.875-<213.0625 d)", lambda r: (not r["has_med_err"]) and (not r["has_rsv_loe"]) and within_age_band(r["age_days"], r["zero_span_days"], 60.875, 213.0625), "Descriptive comparison to external non-pooled CANVAS (all surveyed provinces, age at immunization, reported administration: 2-6m 57.6%, 425/738); cannot identify under-recording or routing amount"),
        ("Reports with a selected error PT", lambda r: r["has_med_err"], "Reports carrying >=1 selected medication/administration error PT"),
    ]:
        us_st = [r for r in us_sub if pred(r)]
        nus_st = [r for r in nus_sub if pred(r)]
        add_chan_row("vaccine_colisting_stratified", f"Co-listed pediatric-eligible vaccine | {strata_name}", us_st, nus_st, lambda r: r["has_ped_vax"], s_note)

    # Constant-endpoint geographic hypersensitivity contrasts across ALL denominator conventions
    us_mneg = [r for r in us_sub if not r["has_rsv_loe"]]
    nus_mneg = [r for r in nus_sub if not r["has_rsv_loe"]]
    us_noerr = [r for r in us_sub if not r["has_med_err"]]
    nus_noerr = [r for r in nus_sub if not r["has_med_err"]]
    us_noerr_mneg = [r for r in us_noerr if not r["has_rsv_loe"]]
    nus_noerr_mneg = [r for r in nus_noerr if not r["has_rsv_loe"]]
    us_spont = [r for r in us_sub if r["is_spontaneous"]]
    nus_spont = [r for r in nus_sub if r["is_spontaneous"]]
    us_spont_mneg = [r for r in us_spont if not r["has_rsv_loe"]]
    nus_spont_mneg = [r for r in nus_spont if not r["has_rsv_loe"]]

    # Illustrative sensitivity removing device/syringe/product-only and No-adverse-event-only reports from marker- & error-PT-absent stratum
    us_noerr_mneg_excl_dev_noae = [r for r in us_noerr_mneg if not (r["only_dev_stor_qual_pts"] or r["only_no_adverse_event_pt"])]
    nus_noerr_mneg_excl_dev_noae = [r for r in nus_noerr_mneg if not (r["only_dev_stor_qual_pts"] or r["only_no_adverse_event_pt"])]
    us_noerr_mneg_excl_dev_nonl = [r for r in us_noerr_mneg if not (r["only_dev_syr_prod_no_needle_pts"] or r["only_no_adverse_event_pt"])]
    nus_noerr_mneg_excl_dev_nonl = [r for r in nus_noerr_mneg if not (r["only_dev_syr_prod_no_needle_pts"] or r["only_no_adverse_event_pt"])]

    tier_geo_defs = [
        ("Tier 1: Explicit anaphylaxis/hypersensitivity", lambda r: r["has_tier1_anaph_hyp"]),
        ("Tier 2: Strict immunologic/mucocutaneous", lambda r: r["has_tier2_strict_imm"]),
        ("Tier 3A: FDA Sec 5.1 verbatim (4 PTs)", lambda r: r["has_tier3a_sec51_verbatim"]),
        ("Tier 3B: FDA Sec 5.1 + Tier 1", lambda r: r["has_tier3b_sec51_plus_t1"]),
        ("Tier 3C: Sec 5.1 + Tier 1 + Neonatal/HHE", lambda r: r["has_tier3c_sec51_expanded"]),
        ("Tier 4: FDA Sec 6.1 Table 3 grouped Rash", lambda r: r["has_tier4_sec61_rash"]),
    ]

    # (a) Unfiltered (all reports denominator)
    for t_lbl, t_pred in tier_geo_defs:
        add_chan_row("hyp_geo_unfiltered_all_denom", f"{t_lbl} | All reports (unfiltered)", us_sub, nus_sub, t_pred, f"Endpoint held constant; nominal report-level test; denominator = all reports ({len(us_sub)} US vs {len(nus_sub)} Non-US)")

    # (b) Joint proportion: marker-absent numerator / all-reports denominator
    for t_lbl, t_pred in tier_geo_defs[2:5]:
        add_chan_row(
            "hyp_geo_joint_marker_absent_all_denom",
            f"{t_lbl} | Marker-absent numerator / all reports",
            us_sub,
            nus_sub,
            lambda r, p=t_pred: p(r) and (not r["has_rsv_loe"]),
            f"Joint share among ALL reports (numerator excludes RSV/LOE/LRTI-marker reports; denominator retains all {len(us_sub)} US vs {len(nus_sub)} Non-US)",
        )

    # (c) Conditional on marker-absent subcohort
    for t_lbl, t_pred in tier_geo_defs:
        add_chan_row("hyp_geo_cond_marker_absent_denom", f"{t_lbl} | Among marker-absent reports", us_mneg, nus_mneg, t_pred, f"Both numerator and denominator exclude RSV/LOE/LRTI-marker reports ({len(us_mneg)} US vs {len(nus_mneg)} Non-US)")

    # (d) Conditional on reports without a selected error PT
    for t_lbl, t_pred in tier_geo_defs:
        add_chan_row("hyp_geo_cond_no_error_pt", f"{t_lbl} | Among reports without a selected error PT", us_noerr, nus_noerr, t_pred, f"Excludes reports carrying a selected medication/administration error PT from denominator ({len(us_noerr)} US vs {len(nus_noerr)} Non-US)")

    # (e) Conditional on reports without a selected error PT AND marker-absent
    for t_lbl, t_pred in tier_geo_defs:
        add_chan_row("hyp_geo_cond_no_error_pt_marker_absent", f"{t_lbl} | Among marker- and error-PT-absent reports", us_noerr_mneg, nus_noerr_mneg, t_pred, f"Primary stratum without selected error PT and without composite marker ({len(us_noerr_mneg)} US vs {len(nus_noerr_mneg)} Non-US)")

    # (e2) Illustrative sensitivity excluding device/syringe/product-only and No-adverse-event-only reports
    add_chan_row(
        "hyp_geo_illustrative_device_noae_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker- & error-PT-absent excl. device/syringe/product-only & No-AE-only (excl. needle)",
        us_noerr_mneg_excl_dev_nonl,
        nus_noerr_mneg_excl_dev_nonl,
        lambda r: r["has_tier3b_sec51_plus_t1"],
        f"Illustrative sensitivity removing 3 US & 21 Non-US device/syringe/product-only (incl. 25416390) + 2 US & 2 Non-US No-adverse-event-only reports ({len(us_noerr_mneg_excl_dev_nonl)} US vs {len(nus_noerr_mneg_excl_dev_nonl)} Non-US)",
    )
    add_chan_row(
        "hyp_geo_illustrative_device_noae_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker- & error-PT-absent excl. all DEVICE_STORAGE_QUALITY-only (incl. needle) & No-AE-only",
        us_noerr_mneg_excl_dev_noae,
        nus_noerr_mneg_excl_dev_noae,
        lambda r: r["has_tier3b_sec51_plus_t1"],
        f"Illustrative sensitivity also removing 1 US & 1 Non-US Needle-issue-only reports (4 US & 22 Non-US + 2/2 No-AE-only; {len(us_noerr_mneg_excl_dev_noae)} US vs {len(nus_noerr_mneg_excl_dev_noae)} Non-US)",
    )

    # (f) Spontaneous-only sensitivity (reporttype=1)
    add_chan_row("hyp_geo_spontaneous_sensitivity", "Tier 3B: FDA Sec 5.1 + Tier 1 | Spontaneous-only, all denom", us_spont, nus_spont, lambda r: r["has_tier3b_sec51_plus_t1"], f"Sensitivity restricted to reporttype=1 ({len(us_spont)} US vs {len(nus_spont)} Non-US)")
    add_chan_row("hyp_geo_spontaneous_sensitivity", "Tier 3B: FDA Sec 5.1 + Tier 1 | Spontaneous-only, marker-absent denom", us_spont_mneg, nus_spont_mneg, lambda r: r["has_tier3b_sec51_plus_t1"], f"Sensitivity restricted to reporttype=1 & marker-absent ({len(us_spont_mneg)} US vs {len(nus_spont_mneg)} Non-US)")

    # (g) Linked-cluster sensitivity for principal Tier 3B geographic contrasts (1 cluster per geography & eligible stratum)
    mneg_all = [r for r in report_rows if not r["has_rsv_loe"]]
    noerr_mneg_all = [r for r in report_rows if (not r["has_rsv_loe"]) and (not r["has_med_err"])]
    cl_t3b_mneg_reg = add_cluster_chan_row(
        "hyp_geo_linked_cluster_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker-absent (regulatory-ID clusters)",
        mneg_all, lambda r: r["has_tier3b_sec51_plus_t1"], reg_root,
        "1 cluster per geography & eligible stratum (positive if any eligible ID meets Tier 3B; 0 clusters cross US/Non-US)",
    )
    cl_t3b_mneg_comb = add_cluster_chan_row(
        "hyp_geo_linked_cluster_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker-absent (combined exact-sig U reg-ID clusters)",
        mneg_all, lambda r: r["has_tier3b_sec51_plus_t1"], comb_root,
        "1 cluster per geography & eligible stratum (positive if any eligible ID meets Tier 3B; 0 clusters cross US/Non-US)",
    )
    cl_t3b_cmneg_reg = add_cluster_chan_row(
        "hyp_geo_linked_cluster_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker- and error-PT-absent (regulatory-ID clusters)",
        noerr_mneg_all, lambda r: r["has_tier3b_sec51_plus_t1"], reg_root,
        "1 cluster per geography & eligible stratum (positive if any eligible ID meets Tier 3B; 0 clusters cross US/Non-US)",
    )
    cl_t3b_cmneg_comb = add_cluster_chan_row(
        "hyp_geo_linked_cluster_sensitivity",
        "Tier 3B: FDA Sec 5.1 + Tier 1 | Marker- and error-PT-absent (combined exact-sig U reg-ID clusters)",
        noerr_mneg_all, lambda r: r["has_tier3b_sec51_plus_t1"], comb_root,
        "1 cluster per geography & eligible stratum (positive if any eligible ID meets Tier 3B; 0 clusters cross US/Non-US)",
    )

    write_csv(
        BASE_DIR / "faers_nirsevimab_channel_architecture.csv",
        [
            "category", "metric", "us_k", "us_n", "us_pct", "us_ci95",
            "nonus_k", "nonus_n", "nonus_pct", "nonus_ci95",
            "sample_or_us_vs_nonus", "conditional_exact_ci95", "nominal_fisher_p_two_sided", "note",
        ],
        chan_rows,
    )

    # 4. HYPERSENSITIVITY ASCERTAINMENT, MARKER DECOMPOSITION, DUPLICATE & COHORT-FILTER SENSITIVITY CSV
    hyp_specs = [
        # Composite hierarchical tiers
        ("Composite_Tier", "TIER1_EXPLICIT_ANAPH_HYP", "Tier 1: Explicit Anaphylaxis / Hypersensitivity PTs", lambda r: r["has_tier1_anaph_hyp"], None),
        ("Composite_Tier", "TIER2_STRICT_IMMUNOLOGIC", "Tier 2: Strict Immunologic (Tier 1 + Angioedema/Facial Swelling + Systemic Urticaria)", lambda r: r["has_tier2_strict_imm"], None),
        ("Composite_Tier", "TIER2B_STRICT_IMM_INCL_ISU", "Tier 2b: Strict Immunologic incl. Injection Site Urticaria", lambda r: r["has_tier2_strict_imm_incl_isu"], None),
        ("Composite_Tier", "TIER3A_SEC51_VERBATIM", "Tier 3A: FDA Sec 5.1 Verbatim Manifestations (Urticaria/Dyspnoea/Cyanosis/Hypotonia)", lambda r: r["has_tier3a_sec51_verbatim"], None),
        ("Composite_Tier", "TIER3B_SEC51_PLUS_TIER1", "Tier 3B: FDA Sec 5.1 Verbatim + Tier 1 Explicit Anaphylaxis/Hypersensitivity", lambda r: r["has_tier3b_sec51_plus_t1"], None),
        ("Composite_Tier", "TIER3C_SEC51_NEONATAL_EXP", "Tier 3C: Sec 5.1 + Tier 1 + Neonatal-Qualified/Exploratory HHE Extension", lambda r: r["has_tier3c_sec51_expanded"], None),
        ("Composite_Tier", "TIER3_NEONATAL_EXT_ONLY", "Neonatal/HHE Extension ONLY (additional matching IDs beyond Tier 3B)", lambda r: r["has_neonatal_ext_only"], None),
        ("Composite_Tier", "TIER3_NEONATAL_QUAL_ONLY", "Neonatal-Qualified Sec 5.1 PTs ONLY (excl. exploratory HHE; beyond Tier 3B)", lambda r: r["has_neonatal_qual_only"], None),
        ("Composite_Tier", "TIER3_EXPLORATORY_HHE_ONLY", "Exploratory HHE ONLY (beyond Tier 3B and neonatal-qualified Sec 5.1 PTs)", lambda r: r["has_hhe_only"], None),
        ("Composite_Tier", "TIER4_SEC61_GROUPED_RASH", "Tier 4: FDA Sec 6.1 Table 3 Grouped Rash (4 PTs)", lambda r: r["has_tier4_sec61_rash"], None),
        ("Composite_Tier", "REF_SEC61_GROUPED_ISR", "Reference: FDA Sec 6.1 Table 3 Injection Site Reaction (5 PTs)", lambda r: r["has_sec61_isr"], None),
        ("Composite_Tier", "REF_APNOEA_CLUSTER", "Reference Non-Label Respiratory: Apnoea / Infantile Apnoea", lambda r: bool(r["pts"] & {"Apnoea", "Infantile apnoea"}), None),
        # Pure single MedDRA PTs
        ("Pure_PT", "PT_ANAPHYLACTIC_REACTION", "Anaphylactic reaction", lambda r: "Anaphylactic reaction" in r["pts"], "Anaphylactic reaction"),
        ("Pure_PT", "PT_HYPERSENSITIVITY", "Hypersensitivity", lambda r: "Hypersensitivity" in r["pts"], "Hypersensitivity"),
        ("Pure_PT", "PT_DRUG_HYPERSENSITIVITY", "Drug hypersensitivity", lambda r: "Drug hypersensitivity" in r["pts"], "Drug hypersensitivity"),
        ("Pure_PT", "PT_ANGIOEDEMA", "Angioedema", lambda r: "Angioedema" in r["pts"], "Angioedema"),
        ("Pure_PT", "PT_SWELLING_FACE", "Swelling face", lambda r: "Swelling face" in r["pts"], "Swelling face"),
        ("Pure_PT", "PT_LIP_SWELLING", "Lip swelling", lambda r: "Lip swelling" in r["pts"], "Lip swelling"),
        ("Pure_PT", "PT_URTICARIA", "Urticaria", lambda r: "Urticaria" in r["pts"], "Urticaria"),
        ("Pure_PT", "PT_INJ_SITE_URTICARIA", "Injection site urticaria", lambda r: "Injection site urticaria" in r["pts"], "Injection site urticaria"),
        ("Pure_PT", "PT_DYSPNOEA", "Dyspnoea", lambda r: "Dyspnoea" in r["pts"], "Dyspnoea"),
        ("Pure_PT", "PT_CYANOSIS", "Cyanosis", lambda r: "Cyanosis" in r["pts"], "Cyanosis"),
        ("Pure_PT", "PT_HYPOTONIA", "Hypotonia", lambda r: "Hypotonia" in r["pts"], "Hypotonia"),
        ("Pure_PT", "PT_NEONATAL_DYSPNOEA", "Neonatal dyspnoea", lambda r: "Neonatal dyspnoea" in r["pts"], "Neonatal dyspnoea"),
        ("Pure_PT", "PT_CYANOSIS_NEONATAL", "Cyanosis neonatal", lambda r: "Cyanosis neonatal" in r["pts"], "Cyanosis neonatal"),
        ("Pure_PT", "PT_HYPOTONIA_NEONATAL", "Hypotonia neonatal", lambda r: "Hypotonia neonatal" in r["pts"], "Hypotonia neonatal"),
        ("Pure_PT", "PT_HHE", "Hypotonic-hyporesponsive episode (exploratory extension)", lambda r: "Hypotonic-hyporesponsive episode" in r["pts"], "Hypotonic-hyporesponsive episode"),
        ("Pure_PT", "PT_RASH", "Rash", lambda r: "Rash" in r["pts"], "Rash"),
        ("Pure_PT", "PT_RASH_MACULAR", "Rash macular", lambda r: "Rash macular" in r["pts"], "Rash macular"),
        ("Pure_PT", "PT_RASH_PAPULAR", "Rash papular", lambda r: "Rash papular" in r["pts"], "Rash papular"),
        ("Pure_PT", "PT_RASH_MACULOPAPULAR", "Rash maculo-papular", lambda r: "Rash maculo-papular" in r["pts"], "Rash maculo-papular"),
        ("Comparator_PT", "PT_WHEEZING", "Wheezing (non-label respiratory comparator)", lambda r: "Wheezing" in r["pts"], "Wheezing"),
        ("Comparator_PT", "PT_APNOEA", "Apnoea (non-label respiratory comparator)", lambda r: "Apnoea" in r["pts"], "Apnoea"),
        ("Comparator_PT", "PT_INFANTILE_APNOEA", "Infantile apnoea (non-label respiratory comparator)", lambda r: "Infantile apnoea" in r["pts"], "Infantile apnoea"),
    ]

    hyp_rows: list[dict] = []
    for kind, code, label, pred, pt_name in hyp_specs:
        sub = [r for r in report_rows if pred(r)]
        n = len(sub)
        raw_occ = raw_pt_occurrences[pt_name] if pt_name else ""
        rsv_spec_n = sum(1 for r in sub if r["has_rsv_specific"])
        loe_no_rsv_n = sum(1 for r in sub if r["has_loe_without_rsv"])
        lrti_only_n = sum(1 for r in sub if r["has_nonspec_lrti_only"])
        comp_pos_n = sum(1 for r in sub if r["has_rsv_loe"])
        comp_abs_n = n - comp_pos_n
        comp_lo, comp_hi = wilson_ci(comp_pos_n, n)
        mabs_neuro_n = sum(1 for r in sub if (not r["has_rsv_loe"]) and r["has_neuro_brue"])

        num_n = sum(1 for r in sub if r["age_tier"] == "numeric_age")
        ag_n = sum(1 for r in sub if r["age_tier"] == "agegroup_only")
        miss_n = sum(1 for r in sub if r["age_tier"] == "completely_missing")
        miss_num_n = ag_n + miss_n
        us_n = sum(1 for r in sub if r["is_us"])
        ser_n = sum(1 for r in sub if r["serious"])
        ped_vax_n = sum(1 for r in sub if r["has_ped_vax"])
        adult_only_vax_n = sum(1 for r in sub if r["has_adult_only_vax"])
        susp_n = sum(1 for r in sub if r["is_suspect"])
        sole_susp_n = sum(1 for r in sub if r["role_cat"] == "sole_suspect")
        spont_n = sum(1 for r in sub if r["is_spontaneous"])

        # Deduplication sensitivity cluster counts
        n_reg_cl = len({reg_root[r["safetyreportid"]] for r in sub})
        n_comb_cl = len({comb_root[r["safetyreportid"]] for r in sub})

        # Strictly nested progressive cohort filters (1 -> 2 -> 3 -> 4) + all-roles alternatives
        f_susp = sum(1 for r in sub if r["is_suspect"])
        f_susp_rec_ped = sum(1 for r in sub if r["is_suspect"] and r["in_recovered_pediatric_24m"])
        f_susp_num24 = sum(1 for r in sub if r["is_suspect"] and r["in_numeric_only_24m"])
        f_strict_cc = sum(1 for r in sub if r["is_suspect"] and r["in_positive_numeric_24m"])
        f_rec_ped_all = sum(1 for r in sub if r["in_recovered_pediatric_24m"])
        f_num24_all = sum(1 for r in sub if r["in_numeric_only_24m"])
        f_touffaha = sum(1 for r in sub if r["in_touffaha_window"] and r["is_suspect"] and r["in_numeric_only_24m"])

        # Start-to-initial-receive administrative duration for marker-absent subset (fallback to full subset if 0)
        dur_sub = [r for r in sub if not r["has_rsv_loe"]] if comp_abs_n > 0 else sub
        d_vals = [r["dur_start_to_init"] for r in dur_sub if r["dur_start_to_init"] is not None]
        med_d, n_d, dur_label = median_iqr_str(d_vals, len(dur_sub))

        hyp_rows.append({
            "endpoint_type": kind,
            "endpoint_code": code,
            "endpoint_label": label,
            "n_unique_reports": n,
            "raw_pt_occurrences": raw_occ,
            "pct_of_all_reports": f"{100.0 * n / n_total:.2f}",
            "rsv_specific_n": rsv_spec_n,
            "rsv_specific_pct": f"{100.0 * rsv_spec_n / n:.2f}" if n else "0.00",
            "loe_only_no_rsv_n": loe_no_rsv_n,
            "nonspec_lrti_only_n": lrti_only_n,
            "composite_marker_present_n": comp_pos_n,
            "composite_marker_present_pct": f"{100.0 * comp_pos_n / n:.2f}" if n else "0.00",
            "composite_marker_ci95": f"{comp_lo:.2f}–{comp_hi:.2f}",
            "composite_marker_absent_n": comp_abs_n,
            "composite_marker_absent_pct": f"{100.0 * comp_abs_n / n:.2f}" if n else "0.00",
            "marker_absent_neuro_brue_n": mabs_neuro_n,
            "numeric_age_n": num_n,
            "agegroup_only_n": ag_n,
            "completely_missing_age_n": miss_n,
            "missing_numeric_pct": f"{100.0 * miss_num_n / n:.2f}" if n else "0.00",
            "us_n": us_n,
            "nonus_n": n - us_n,
            "serious_n": ser_n,
            "spontaneous_rt1_n": spont_n,
            "unique_reg_id_clusters_n": n_reg_cl,
            "unique_exact_or_reg_id_clusters_n": n_comb_cl,
            "pediatric_vax_colisted_n": ped_vax_n,
            "adult_only_vax_colisted_n": adult_only_vax_n,
            "suspect_role_n": susp_n,
            "sole_suspect_n": sole_susp_n,
            "retained_suspect_only_n": f_susp,
            "retained_suspect_rec_ped24m_n": f_susp_rec_ped,
            "retained_suspect_num_le24m_n": f_susp_num24,
            "retained_strict_pos_num_susp_n": f_strict_cc,
            "retained_strict_pct": f"{100.0 * f_strict_cc / n:.2f}" if n else "0.00",
            "retained_recovered_ped24m_all_roles_n": f_rec_ped_all,
            "retained_numeric_le24m_all_roles_n": f_num24_all,
            "retained_retro_init_le202503_n": f_touffaha,
            "marker_absent_median_start_to_init_days": med_d,
            "marker_absent_dated_n": n_d,
            "marker_absent_duration_summary": dur_label,
        })

    write_csv(
        BASE_DIR / "faers_nirsevimab_hypersensitivity_ascertainment.csv",
        [
            "endpoint_type", "endpoint_code", "endpoint_label",
            "n_unique_reports", "raw_pt_occurrences", "pct_of_all_reports",
            "rsv_specific_n", "rsv_specific_pct", "loe_only_no_rsv_n", "nonspec_lrti_only_n",
            "composite_marker_present_n", "composite_marker_present_pct", "composite_marker_ci95",
            "composite_marker_absent_n", "composite_marker_absent_pct", "marker_absent_neuro_brue_n",
            "numeric_age_n", "agegroup_only_n", "completely_missing_age_n", "missing_numeric_pct",
            "us_n", "nonus_n", "serious_n", "spontaneous_rt1_n",
            "unique_reg_id_clusters_n", "unique_exact_or_reg_id_clusters_n",
            "pediatric_vax_colisted_n", "adult_only_vax_colisted_n",
            "suspect_role_n", "sole_suspect_n",
            "retained_suspect_only_n", "retained_suspect_rec_ped24m_n", "retained_suspect_num_le24m_n",
            "retained_strict_pos_num_susp_n", "retained_strict_pct",
            "retained_recovered_ped24m_all_roles_n", "retained_numeric_le24m_all_roles_n",
            "retained_retro_init_le202503_n",
            "marker_absent_median_start_to_init_days", "marker_absent_dated_n", "marker_absent_duration_summary",
        ],
        hyp_rows,
    )

    # 5. INDICATION ATTRIBUTION CSV (drug-entry + mutually exclusive 5-category report-level hierarchy + summary flags)
    ind_rows: list[dict] = []
    cat_order = [
        ("prophylaxis_immunisation", "Explicit prophylaxis / immunisation (e.g., RSV immunisation, antiviral prophylaxis)"),
        ("target_disease_coded", "Target disease coded as indication (e.g., RSV infection / RSV bronchiolitis)"),
        ("other_specified", "Other specified indication (e.g., premature baby, CHD, trisomy 21, asthma)"),
        ("explicit_unknown", "Explicit 'Product used for unknown indication'"),
        ("blank_missing", "Blank / missing indication field"),
    ]
    for geo_lbl, e_sub, r_sub in [
        ("All", nirs_drug_entries, report_rows),
        ("US", [e for e in nirs_drug_entries if e["is_us"]], us_sub),
        ("Non-US", [e for e in nirs_drug_entries if not e["is_us"]], nus_sub),
    ]:
        e_den = len(e_sub)
        r_den = len(r_sub)
        ec = Counter(e["indication_cat"] for e in e_sub)
        for cat_code, cat_desc in cat_order:
            cnt = ec[cat_code]
            ind_rows.append({
                "level": "drug_entry_nirsevimab",
                "geography": geo_lbl,
                "category": cat_code,
                "description": f"{cat_desc} (descriptive drug-entry proportion; nested within reports)",
                "count": cnt,
                "denominator": e_den,
                "pct": f"{100.0 * cnt / e_den:.2f}" if e_den else "0.00",
                "ci95": f"NA (nested within {r_den:,} reports)",
            })
        # Mutually exclusive 5-category hierarchical report-level rows (matches drug-entry legend 1:1)
        for lvl, field_key in [
            ("report_hier_via_nirsevimab_entry", "nirs_ind_hier"),
            ("report_hier_via_any_drug_entry", "any_ind_hier"),
        ]:
            hc = Counter(r[field_key] for r in r_sub)
            for cat_code, cat_desc in cat_order:
                cnt = hc[cat_code]
                lo, hi = wilson_ci(cnt, r_den)
                ind_rows.append({
                    "level": lvl,
                    "geography": geo_lbl,
                    "category": cat_code,
                    "description": f"Hierarchical report-level ({cat_desc})",
                    "count": cnt,
                    "denominator": r_den,
                    "pct": f"{100.0 * cnt / r_den:.2f}" if r_den else "0.00",
                    "ci95": f"{lo:.2f}–{hi:.2f}",
                })
        # Non-exclusive presence summary flags
        for lvl, m_key, desc, pred in [
            ("report_via_nirsevimab_entry", "known_non_unknown_indication", "Any non-blank, non-unknown indication on a nirsevimab entry", lambda r: r["nirs_ind_known"]),
            ("report_via_nirsevimab_entry", "prophylaxis_immunisation", "Explicit prophylaxis/immunisation indication on a nirsevimab entry", lambda r: r["nirs_ind_proph"]),
            ("report_via_nirsevimab_entry", "target_disease_coded", "Target disease (RSV infection/bronchiolitis) coded on a nirsevimab entry", lambda r: r["nirs_ind_target_dis"]),
            ("report_via_any_drug_entry", "known_non_unknown_indication", "Any non-blank, non-unknown indication on ANY drug entry in report", lambda r: r["any_ind_known"]),
            ("report_via_any_drug_entry", "prophylaxis_immunisation", "Explicit prophylaxis/immunisation indication on ANY drug entry in report", lambda r: r["any_ind_proph"]),
        ]:
            cnt = sum(1 for r in r_sub if pred(r))
            lo, hi = wilson_ci(cnt, r_den)
            ind_rows.append({
                "level": lvl,
                "geography": geo_lbl,
                "category": m_key,
                "description": desc,
                "count": cnt,
                "denominator": r_den,
                "pct": f"{100.0 * cnt / r_den:.2f}" if r_den else "0.00",
                "ci95": f"{lo:.2f}–{hi:.2f}",
            })

    write_csv(
        BASE_DIR / "faers_nirsevimab_indication_audit.csv",
        ["level", "geography", "category", "description", "count", "denominator", "pct", "ci95"],
        ind_rows,
    )

    # 6. FULL UNTRUNCATED FDA LABEL AUDIT CSV (TRUE VERBATIM EXCERPTS + DYNAMIC COUNTS + SECTIONS 2.1 & 2.2)
    sec1 = " ".join(label_rec.get("indications_and_usage") or [])
    sec2 = " ".join(label_rec.get("dosage_and_administration") or [])
    sec4 = " ".join(label_rec.get("contraindications") or [])
    sec5 = " ".join(label_rec.get("warnings_and_cautions") or [])
    sec6 = " ".join(label_rec.get("adverse_reactions") or [])
    sec84 = " ".join(label_rec.get("pediatric_use") or [])
    sec8 = " ".join(label_rec.get("use_in_specific_populations") or [])

    # Dynamic FAERS counts for operational mappings (zero hardcoded counts/percentages)
    n_num_24m = sum(1 for r in report_rows if r["in_numeric_only_24m"])
    n_ag_12 = sum(1 for r in report_rows if r["age_tier"] == "agegroup_only" and r["age_group"] in ("1", "2"))
    n_rec_24m = sum(1 for r in report_rows if r["in_recovered_pediatric_24m"])
    n_wt_miss = n_total - n_wt
    n_multi_entry = sum(1 for r in report_rows if r["n_nirs_entries"] > 1)
    n_ped_vax_us = sum(1 for r in us_sub if r["has_ped_vax"])
    n_ped_vax_nus = sum(1 for r in nus_sub if r["has_ped_vax"])
    n_nonadult_us = sum(1 for r in us_sub if not r["is_adult_ge18"])
    n_nonadult_nus = sum(1 for r in nus_sub if not r["is_adult_ge18"])
    n_t1 = sum(1 for r in report_rows if r["has_tier1_anaph_hyp"])
    n_pt_anaph = sum(1 for r in report_rows if "Anaphylactic reaction" in r["pts"])
    n_pt_hyp = sum(1 for r in report_rows if "Hypersensitivity" in r["pts"])
    n_pt_dhyp = sum(1 for r in report_rows if "Drug hypersensitivity" in r["pts"])
    n_t1_overlap = (n_pt_anaph + n_pt_hyp + n_pt_dhyp) - n_t1
    n_t3a = sum(1 for r in report_rows if r["has_tier3a_sec51_verbatim"])
    n_t3a_mpos = sum(1 for r in report_rows if r["has_tier3a_sec51_verbatim"] and r["has_rsv_loe"])
    n_t3b = sum(r["has_tier3b_sec51_plus_t1"] for r in report_rows)
    n_t3c = sum(r["has_tier3c_sec51_expanded"] for r in report_rows)
    n_t3a_mabs = n_t3a - n_t3a_mpos
    n_neo_only = sum(1 for r in report_rows if r["has_neonatal_ext_only"])
    n_neo_qual = sum(1 for r in report_rows if r["has_neonatal_qual_only"])
    n_neo_hhe = sum(1 for r in report_rows if r["has_hhe_only"])
    n_neo_spont = sum(1 for r in report_rows if r["has_neonatal_ext_only"] and r["is_spontaneous"])
    n_neo_qual_spont = sum(1 for r in report_rows if r["has_neonatal_qual_only"] and r["is_spontaneous"])
    n_neo_hhe_spont = sum(1 for r in report_rows if r["has_hhe_only"] and r["is_spontaneous"])
    n_neo_reg_cl = len({reg_root[r["safetyreportid"]] for r in report_rows if r["has_neonatal_ext_only"]})
    n_t4 = sum(1 for r in report_rows if r["has_tier4_sec61_rash"])
    n_t4_mpos = sum(1 for r in report_rows if r["has_tier4_sec61_rash"] and r["has_rsv_loe"])
    n_t4_mnum = sum(1 for r in report_rows if r["has_tier4_sec61_rash"] and r["age_tier"] != "numeric_age")
    n_isr = sum(1 for r in report_rows if r["has_sec61_isr"])
    n_isr_mpos = sum(1 for r in report_rows if r["has_sec61_isr"] and r["has_rsv_loe"])
    n_isr_mnum = sum(1 for r in report_rows if r["has_sec61_isr"] and r["age_tier"] != "numeric_age")
    n_older_tot = len(older_rows)
    n_older_us = sum(1 for r in older_rows if r["is_us"])
    n_older_nus = n_older_tot - n_older_us

    label_audit_rows = [
        {
            "fda_section": "Section 1 (Indications and Usage)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("first RSV season" in sec1 and "up to 24 months" in sec1) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec1,
                "BEYFORTUS is indicated for the prevention of Respiratory Syncytial Virus (RSV) lower respiratory tract disease in:",
                "through their second RSV season.",
            ),
            "faers_operational_mapping": f"Pediatric age <=24m rule: {n_num_24m} numeric-age + {n_ag_12} agegroup-only neonate/infant = {n_rec_24m}/{n_total} ({100.0 * n_rec_24m / n_total:.2f}%)",
        },
        {
            "fda_section": "Section 2.1 (Recommended Dosage)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("Less than 5 kg 50 mg" in _norm_ws(sec2) and "200 mg administered as two IM injections" in _norm_ws(sec2)) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec2,
                "Table 1 Recommended Dosage of BEYFORTUS for the First RSV Season",
                "200 mg administered as two IM injections of (2 × 100 mg)",
            ),
            "faers_operational_mapping": f"patientweight missing in {n_wt_miss}/{n_total} ({100.0 * n_wt_miss / n_total:.2f}%), precluding <5 kg vs >=5 kg dose audit; {n_multi_entry} reports list >=2 nirsevimab drug entries",
        },
        {
            "fda_section": "Section 2.2 (Administration Instructions & Co-administration)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("BEYFORTUS can be given concomitantly with childhood vaccines" in _norm_ws(sec2) and "50 mg and a 100 mg pre-filled syringe" in _norm_ws(sec2)) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec2,
                "BEYFORTUS can be given concomitantly with childhood vaccines",
                "There is no information regarding co-administration of BEYFORTUS with other immunoglobulin products.",
            ),
            "faers_operational_mapping": f"Audited co-listed pediatric-eligible active vaccines (non-adult numerator): {n_ped_vax_us}/{len(us_sub)} all US ({100.0 * n_ped_vax_us / len(us_sub):.2f}%) / {n_ped_vax_us}/{n_nonadult_us} non-adult US ({100.0 * n_ped_vax_us / n_nonadult_us:.2f}%); {n_ped_vax_nus}/{len(nus_sub)} all Non-US ({100.0 * n_ped_vax_nus / len(nus_sub):.2f}%) / {n_ped_vax_nus}/{n_nonadult_nus} non-adult Non-US ({100.0 * n_ped_vax_nus / n_nonadult_nus:.2f}%)",
        },
        {
            "fda_section": "Section 4 (Contraindications)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("serious hypersensitivity reactions, including anaphylaxis" in sec4.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec4,
                "BEYFORTUS is contraindicated in infants and children with a history of serious hypersensitivity reactions, including anaphylaxis",
                "[see Warnings and Precautions (5.1) and Description (11) ] .",
            ),
            "faers_operational_mapping": f"Tier 1 explicit anaphylaxis/hypersensitivity: {n_t1} reports (Anaphylactic reaction n={n_pt_anaph}, Hypersensitivity n={n_pt_hyp}, Drug hypersensitivity n={n_pt_dhyp}; {n_t1_overlap} overlap)",
        },
        {
            "fda_section": "Section 5.1 (Warnings and Precautions: Hypersensitivity Reactions Including Anaphylaxis)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("urticaria, dyspnea, cyanosis, and/or hypotonia" in sec5.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec5,
                "Serious hypersensitivity reactions have been reported following BEYFORTUS administration.",
                "Anaphylaxis has been observed with human immunoglobulin G1 (IgG1) monoclonal antibodies.",
            ),
            "faers_operational_mapping": f"Pediatric labeling spells 'dyspnea' (mapped to MedDRA PT 'Dyspnoea'). Tier 3A (four mapped PTs): {n_t3a} total ({n_t3a_mpos} marker-present [{100.0 * n_t3a_mpos / n_t3a:.2f}%], {n_t3a_mabs} marker-absent); Tier 3B: {n_t3b} report IDs; Tier 3C: {n_t3c} report IDs, including {n_neo_only} beyond Tier 3B ({n_neo_qual} neonatal-qualified + {n_neo_hhe} exploratory HHE-qualifying; {n_neo_reg_cl} reg-ID clusters; {n_neo_spont} spontaneous [{n_neo_qual_spont}+{n_neo_hhe_spont}])",
        },
        {
            "fda_section": "Section 6.1 Table 3 (Clinical Trials Experience: Rash)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("rash, rash macular, rash maculo-papular, rash papular" in sec6.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec6,
                "Rash Rash was defined by the following grouped preferred terms: rash, rash macular, rash maculo-papular, rash papular.",
                "0.9 0.6",
            ),
            "faers_operational_mapping": f"Tier 4 grouped Rash: {n_t4} unique reports ({100.0 * n_t4_mpos / n_t4:.2f}% marker-present; {n_t4_mnum}/{n_t4} missing numeric age)",
        },
        {
            "fda_section": "Section 6.1 Table 3 (Clinical Trials Experience: Injection Site Reaction)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("injection site reaction, injection site pain, injection site induration" in sec6.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec6,
                "Injection site reaction Injection site reaction was defined by the following grouped preferred terms: injection site reaction, injection site pain, injection site induration, injection site edema, injection site swelling.",
                "0.3 0",
            ),
            "faers_operational_mapping": f"Reference grouped ISR: {n_isr} unique reports ({100.0 * n_isr_mpos / n_isr:.2f}% marker-present; {n_isr_mnum}/{n_isr} missing numeric age)",
        },
        {
            "fda_section": "Section 6.2 (Postmarketing Experience)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("6.2 postmarketing experience" in sec6.lower() and "hypersensitivity reactions" in sec6.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec6,
                "6.2 Postmarketing Experience The following adverse reactions have been identified during post approval use of BEYFORTUS.",
                "Hypersensitivity reactions [see Warnings and Precautions (5.1) ] .",
            ),
            "faers_operational_mapping": "Direct regulatory grounding for descriptive, non-causal reporting-quality ascertainment",
        },
        {
            "fda_section": "Section 8.1 & 8.2 (Pregnancy and Lactation)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("8.1 pregnancy" in sec8.lower() and "8.2 lactation" in sec8.lower() and "females of reproductive potential" in sec8.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec8,
                "8.1 Pregnancy BEYFORTUS is not indicated for use in females of reproductive potential.",
                "8.2 Lactation BEYFORTUS is not indicated for use in females of reproductive potential.",
            ),
            "faers_operational_mapping": f"Adult/maternal age-at-event flags in FAERS (subset of {n_older_tot} >24m/adult flags; age at event cannot establish age at dosing)",
        },
        {
            "fda_section": "Section 8.4 (Pediatric Use)",
            "effective_time": label_rec.get("effective_time", ""),
            "set_id": label_rec.get("set_id", ""),
            "version": label_rec.get("version", ""),
            "verified_present": "YES" if ("not been established in children older than 24 months of age" in sec84.lower()) else "NO",
            "verbatim_key_excerpt": _extract_verbatim_substring(
                sec84,
                "The safety and effectiveness of BEYFORTUS have not been established in children older than 24 months of age.",
                "older than 24 months of age.",
            ),
            "faers_operational_mapping": f"Age-at-event >24m or Adult flags in FAERS: {n_older_tot} total ({n_older_us} US, {n_older_nus} Non-US), calculated from FAERS age fields. The quotation comes from the label pediatric_use field.",
        },
    ]

    write_csv(
        BASE_DIR / "faers_nirsevimab_label_audit.csv",
        ["fda_section", "effective_time", "set_id", "version", "verified_present", "verbatim_key_excerpt", "faers_operational_mapping"],
        label_audit_rows,
    )

    # 7. QUARTERLY SERIES CSV (2023Q4 - 2026Q3)
    quarters = sorted({r["year_quarter"] for r in report_rows})
    q_rows: list[dict] = []
    for q in quarters:
        qs = [r for r in report_rows if r["year_quarter"] == q]
        n = len(qs)
        n_us = sum(1 for r in qs if r["is_us"])
        n_num = sum(1 for r in qs if r["age_tier"] == "numeric_age")
        n_ag = sum(1 for r in qs if r["age_tier"] == "agegroup_only")
        n_miss = sum(1 for r in qs if r["age_tier"] == "completely_missing")
        q_rows.append({
            "year_quarter": q,
            "season": qs[0]["season"],
            "n_total": n,
            "n_us": n_us,
            "n_nonus": n - n_us,
            "numeric_age_n": n_num,
            "numeric_age_pct": f"{100.0 * n_num / n:.2f}",
            "agegroup_only_n": n_ag,
            "completely_missing_n": n_miss,
            "completely_missing_pct": f"{100.0 * n_miss / n:.2f}",
            "completely_missing_storage_dev_qual_n": sum(1 for r in qs if r["age_tier"] == "completely_missing" and r["has_dev_stor_qual"]),
            "med_error_n": sum(1 for r in qs if r["has_med_err"]),
            "rsv_specific_n": sum(1 for r in qs if r["has_rsv_specific"]),
            "composite_marker_present_n": sum(1 for r in qs if r["has_rsv_loe"]),
            "tier2_strict_imm_n": sum(1 for r in qs if r["has_tier2_strict_imm"]),
            "tier3b_marker_absent_n": sum(1 for r in qs if r["has_tier3b_sec51_plus_t1"] and not r["has_rsv_loe"]),
            "tier3b_marker_present_n": sum(1 for r in qs if r["has_tier3b_sec51_plus_t1"] and r["has_rsv_loe"]),
        })

    write_csv(
        BASE_DIR / "faers_nirsevimab_quarterly_series.csv",
        [
            "year_quarter", "season", "n_total", "n_us", "n_nonus",
            "numeric_age_n", "numeric_age_pct", "agegroup_only_n",
            "completely_missing_n", "completely_missing_pct", "completely_missing_storage_dev_qual_n",
            "med_error_n", "rsv_specific_n", "composite_marker_present_n", "tier2_strict_imm_n",
            "tier3b_marker_absent_n", "tier3b_marker_present_n",
        ],
        q_rows,
    )

    # 8. EXPLICIT OPERATIONAL ICH E11(R1)/E2B NUMERIC-VS-PATIENTAGEGROUP CONCORDANCE CSV
    # Separates exact operational agreement from compatible ambiguous zero-coded entries.
    concordance = Counter()
    n_concordant_exact = 0
    n_compatible_ambiguous = 0
    n_discordant_ich = 0
    for r in report_rows:
        if r["age_tier"] == "numeric_age" and r["age_group"] != "MISSING":
            exp_ag = r["expected_ich_agegroup"]
            obs_ag = r["age_group"]
            bucket, status = evaluate_age_concordance(exp_ag, obs_ag)
            if bucket == "exact":
                n_concordant_exact += 1
            elif bucket == "compatible_ambiguous":
                n_compatible_ambiguous += 1
            else:
                n_discordant_ich += 1
            key = (exp_ag, obs_ag, status)
            concordance[key] += 1

    # Also tally exact boundary alignment points explicitly (28d/4w, 24m/2y, 18y)
    n_bound_28d = sum(1 for r in report_rows if r["age_tier"] == "numeric_age" and r["age_group"] == "2" and r["age_days"] == 28.0)
    n_bound_24m = sum(1 for r in report_rows if r["age_tier"] == "numeric_age" and r["age_group"] == "3" and r["age_days"] == 730.5)
    n_bound_18y = sum(1 for r in report_rows if r["age_tier"] == "numeric_age" and r["age_group"] == "5" and r["age_days"] == 365.25 * 18.0)

    conc_rows = []
    for (exp_ag, obs_ag, status), cnt in sorted(concordance.items()):
        extra = ""
        if exp_ag == "2" and obs_ag == "2":
            extra = f"Includes {n_bound_28d} exact 28-day / 4-week reports (ICH E11 Infant starts at day 28)"
        elif exp_ag == "3" and obs_ag == "3":
            extra = f"Includes {n_bound_24m} exact 24-month / 2-year reports (ICH E11 Child starts at age 2; retained in separate FDA <=24m rule)"
        elif exp_ag == "5" and obs_ag == "5":
            extra = f"Includes {n_bound_18y} exact 18-year reports (chosen operational Adult cutoff at age 18)"
        conc_rows.append({
            "expected_operational_code": exp_ag,
            "expected_operational_label": AGEGROUP_LABELS.get(exp_ag, exp_ag),
            "observed_patientagegroup_code": obs_ag,
            "observed_patientagegroup_label": AGEGROUP_LABELS.get(obs_ag, obs_ag),
            "n_reports": cnt,
            "concordance_status": status,
            "boundary_detail": extra,
        })
    write_csv(
        BASE_DIR / "faers_nirsevimab_age_concordance.csv",
        [
            "expected_operational_code", "expected_operational_label",
            "observed_patientagegroup_code", "observed_patientagegroup_label",
            "n_reports", "concordance_status", "boundary_detail",
        ],
        conc_rows,
    )

    # 9. HEADLINE DISJOINT NOMINAL REPORT-LEVEL & LINKED-CLUSTER CONTRASTS CSV (SAMPLE OR + CONDITIONAL EXACT 95% CIs)
    # Every report-level contrast enforces strict report-level disjointness via assertion.
    def make_disjoint_contrast(name: str, g1: list[dict], g2: list[dict], outcome_pred, note: str = "") -> dict:
        ids1 = {r["safetyreportid"] for r in g1}
        ids2 = {r["safetyreportid"] for r in g2}
        _check_disjoint_ids(name, ids1, ids2)
        a = sum(1 for r in g1 if outcome_pred(r))
        b = len(g1) - a
        c = sum(1 for r in g2 if outcome_pred(r))
        d = len(g2) - c
        orv, lov, hiv, pv = fisher_or_ci(a, b, c, d)
        return {
            "contrast": name,
            "group1_k": a,
            "group1_n": a + b,
            "group1_pct": f"{100.0 * a / (a + b):.2f}" if (a + b) else "0.00",
            "group2_k": c,
            "group2_n": c + d,
            "group2_pct": f"{100.0 * c / (c + d):.2f}" if (c + d) else "0.00",
            "sample_or": fmt_or_bound(orv),
            "conditional_exact_ci95": f"{fmt_or_bound(lov)}–{fmt_or_bound(hiv)}",
            "nominal_fisher_p_two_sided": f"{pv:.3e}",
            "note": note,
        }

    def make_cluster_contrast(name: str, tup: tuple, note: str = "") -> dict:
        a, n1, c, n2, orv, lov, hiv, pv = tup
        return {
            "contrast": name,
            "group1_k": a,
            "group1_n": n1,
            "group1_pct": f"{100.0 * a / n1:.2f}" if n1 else "0.00",
            "group2_k": c,
            "group2_n": n2,
            "group2_pct": f"{100.0 * c / n2:.2f}" if n2 else "0.00",
            "sample_or": fmt_or_bound(orv),
            "conditional_exact_ci95": f"{fmt_or_bound(lov)}–{fmt_or_bound(hiv)}",
            "nominal_fisher_p_two_sided": f"{pv:.3e}",
            "note": note,
        }

    dysp_all = [r for r in report_rows if "Dyspnoea" in r["pts"]]
    urt_all = [r for r in report_rows if "Urticaria" in r["pts"]]
    t2_all = [r for r in report_rows if r["has_tier2_strict_imm"]]
    dysp_t2_overlap = {r["safetyreportid"] for r in dysp_all} & {r["safetyreportid"] for r in t2_all}
    dysp_excl_t2 = [r for r in dysp_all if r["safetyreportid"] not in dysp_t2_overlap]
    t2_excl_dysp = [r for r in t2_all if r["safetyreportid"] not in dysp_t2_overlap]

    apn_all = [r for r in report_rows if bool(r["pts"] & {"Apnoea", "Infantile apnoea"})]
    apn_dedup_comb = _dedup_min_id(apn_all, comb_root)
    t2_dedup_comb = _dedup_min_id(t2_all, comb_root)

    qual5 = [r for r in report_rows if r["qualification"] == "5"]
    qual1 = [r for r in report_rows if r["qualification"] == "1"]
    seas2 = [r for r in report_rows if r["season"] == "2024-2025"]
    seas1 = [r for r in report_rows if r["season"] == "2023-2024"]

    contrast_rows = [
        make_disjoint_contrast(
            "Dyspnoea vs systemic Urticaria: composite RSV/LOE/LRTI marker present",
            dysp_all, urt_all, lambda r: r["has_rsv_loe"],
            "Nominal report-level test; disjoint groups (0 overlap); broad composite marker",
        ),
        make_disjoint_contrast(
            "Dyspnoea vs systemic Urticaria: RSV-specific PT present",
            dysp_all, urt_all, lambda r: r["has_rsv_specific"],
            "Nominal report-level test; disjoint groups (0 overlap); dictionary RSV-specific PT component only",
        ),
        make_disjoint_contrast(
            "Dyspnoea vs Tier 2 strict immunologic (disjoint; excl. 24451668): composite marker present",
            dysp_excl_t2, t2_excl_dysp, lambda r: r["has_rsv_loe"],
            f"Nominal report-level test; excludes {len(dysp_t2_overlap)} overlapping report ({','.join(sorted(dysp_t2_overlap))}) from both arms",
        ),
        make_disjoint_contrast(
            "Dyspnoea vs Tier 2 strict immunologic (disjoint; excl. 24451668): RSV-specific PT present",
            dysp_excl_t2, t2_excl_dysp, lambda r: r["has_rsv_specific"],
            f"Nominal report-level test; excludes {len(dysp_t2_overlap)} overlapping report ({','.join(sorted(dysp_t2_overlap))}); RSV-specific PT component only",
        ),
        make_disjoint_contrast(
            "Apnoea/Infantile apnoea vs Tier 2 strict immunologic (all IDs): missing numeric age",
            apn_all, t2_all, lambda r: r["age_tier"] != "numeric_age",
            "Nominal report-level test; disjoint groups; see linked-representative sensitivity row",
        ),
        make_disjoint_contrast(
            "Apnoea/Infantile apnoea vs Tier 2 (combined exact-sig U reg-ID representatives): missing numeric age",
            apn_dedup_comb, t2_dedup_comb, lambda r: r["age_tier"] != "numeric_age",
            "Grouping sensitivity retaining 1 lexicographically smallest ID per exact-signature or informative reg-ID component (separate infants may share signatures)",
        ),
        make_disjoint_contrast(
            "Consumer (qual=5) vs Physician (qual=1): missing numeric age",
            qual5, qual1, lambda r: r["age_tier"] != "numeric_age",
            "Nominal report-level test; disjoint reporter strata",
        ),
        make_disjoint_contrast(
            "Consumer (qual=5) vs Physician (qual=1): completely missing age",
            qual5, qual1, lambda r: r["age_tier"] == "completely_missing",
            "Nominal report-level test; disjoint reporter strata",
        ),
        make_disjoint_contrast(
            "Season 2 (2024-2025) vs Season 1 (2023-2024): missing numeric age",
            seas2, seas1, lambda r: r["age_tier"] != "numeric_age",
            "Nominal report-level test; disjoint RSV seasons",
        ),
        make_disjoint_contrast(
            "US vs Non-US: report-level missing/unknown nirsevimab indication",
            us_sub, nus_sub, lambda r: not r["nirs_ind_known"],
            f"Nominal report-level test of {n_total:,} unique report IDs. Counts from {len(nirs_drug_entries):,} drug entries are descriptive.",
        ),
        make_cluster_contrast(
            "US vs Non-US Tier 3B | Marker-absent (regulatory-ID clusters)",
            cl_t3b_mneg_reg,
            "Linked-cluster sensitivity (1 cluster per geography & eligible stratum; positive if any eligible ID meets Tier 3B)",
        ),
        make_cluster_contrast(
            "US vs Non-US Tier 3B | Marker-absent (combined exact-sig U reg-ID clusters)",
            cl_t3b_mneg_comb,
            "Linked-cluster sensitivity (1 cluster per geography & eligible stratum; positive if any eligible ID meets Tier 3B)",
        ),
        make_cluster_contrast(
            "US vs Non-US Tier 3B | Marker- & error-PT-absent (regulatory-ID clusters)",
            cl_t3b_cmneg_reg,
            "Linked-cluster sensitivity (1 cluster per geography & eligible stratum; positive if any eligible ID meets Tier 3B)",
        ),
        make_cluster_contrast(
            "US vs Non-US Tier 3B | Marker- & error-PT-absent (combined exact-sig U reg-ID clusters)",
            cl_t3b_cmneg_comb,
            "Linked-cluster sensitivity (1 cluster per geography & eligible stratum; positive if any eligible ID meets Tier 3B)",
        ),
    ]
    write_csv(
        BASE_DIR / "faers_nirsevimab_statistical_contrasts.csv",
        ["contrast", "group1_k", "group1_n", "group1_pct", "group2_k", "group2_n", "group2_pct", "sample_or", "conditional_exact_ci95", "nominal_fisher_p_two_sided", "note"],
        contrast_rows,
    )

    return {
        "n_total": n_total,
        "n_spontaneous_rt1": len(spont_sub),
        "event_last_updated": event_meta.get("last_updated"),
        "label_effective_time": label_rec.get("effective_time"),
        "n_us": len(us_sub),
        "n_nonus": len(nus_sub),
        "n_serious_1": ser_counts["serious"],
        "n_nonserious_2": ser_counts["non_serious"],
        "n_serious_unknown": ser_counts["unknown"],
        "n_numeric_age": sum(1 for r in report_rows if r["age_tier"] == "numeric_age"),
        "n_agegroup_only": sum(1 for r in report_rows if r["age_tier"] == "agegroup_only"),
        "n_completely_missing": sum(1 for r in report_rows if r["age_tier"] == "completely_missing"),
        "n_dup_exact_clusters": n_dup_clusters,
        "n_dup_exact_excess": n_dup_excess,
        "n_dup_reg_id_clusters": n_reg_clusters,
        "n_dup_reg_id_excess": n_reg_excess,
        "n_dup_combined_clusters": n_comb_clusters,
        "n_dup_combined_excess": n_comb_excess,
        "concordance_total": n_concordant_exact + n_compatible_ambiguous + n_discordant_ich,
        "concordance_exact": n_concordant_exact,
        "concordance_compatible_ambiguous": n_compatible_ambiguous,
        "concordance_discordant": n_discordant_ich,
        "n_label_sections_audited": len(label_audit_rows),
        "all_label_sections_verified": all(row["verified_present"] == "YES" for row in label_audit_rows),
    }


def run_self_test() -> None:
    """Comprehensive offline unit tests for OpenFDA validation, age boundaries, classifiers, intervals, and durations."""

    class _FakeResp:
        def __init__(self, payload: bytes):
            self._payload = payload

        def read(self):
            return self._payload

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def make_http_err(code: int, payload: str):
        return urllib.error.HTTPError(
            url="https://api.fda.gov/test",
            code=code,
            msg="ERR",
            hdrs={},
            fp=BytesIO(payload.encode("utf-8")),
        )

    passed = 0

    def check(cond: bool, msg: str) -> None:
        nonlocal passed
        if not cond:
            raise AssertionError(msg)
        passed += 1

    nf_body = json.dumps({"error": {"code": "NOT_FOUND", "message": "No matches found!"}})

    # 1. HTTP 404 NOT_FOUND with "No matches found" -> total=0
    res = fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, nf_body)))
    check(res["meta"]["results"]["total"] == 0 and res["results"] == [], "404 No matches found")

    # 2. Malformed & error OpenFDA payloads -> RuntimeError
    for bad_fn, label in [
        (lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, json.dumps({"error": {"code": "NOT_FOUND", "message": "Invalid route"}}))), "non-match 404"),
        (lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, json.dumps({"error": {"code": "ENDPOINT_NOT_FOUND", "message": "No endpoint"}}))), "ENDPOINT_NOT_FOUND"),
        (lambda req, timeout=30: _FakeResp(nf_body.encode("utf-8")), "HTTP 200 NOT_FOUND"),
        (lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(400, nf_body)), "HTTP 400 NOT_FOUND"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {}}, "results": []}).encode("utf-8")), "missing total"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": -1}}, "results": []}).encode("utf-8")), "negative total"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": True}}, "results": [{"x": 1}]}).encode("utf-8")), "bool True total"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": False}}, "results": []}).encode("utf-8")), "bool False total"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": 0}}}).encode("utf-8")), "zero total without results"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": 0}}, "results": [{"id": 1}]}).encode("utf-8")), "zero total with nonempty results"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": 1}}, "results": []}).encode("utf-8")), "positive total with empty results"),
        (lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": 1}}, "results": [{"a": 1}, {"a": 2}]}).encode("utf-8")), "results longer than total"),
    ]:
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=bad_fn)
        except RuntimeError:
            raised = True
        check(raised, f"Must raise RuntimeError on {label}")

    # 3. Paginated positive results length below total passes validation (0 < len(results) < total)
    pag = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&limit=1",
        use_cache=False,
        opener=lambda req, timeout=30: _FakeResp(json.dumps({"meta": {"results": {"total": 100}}, "results": [{"id": 1}]}).encode("utf-8")),
    )
    check(pag["meta"]["results"]["total"] == 100 and len(pag["results"]) == 1, "paginated positive length < total")

    # 4. Transient HTTP 500 retries before success AND raises RuntimeError when retries are exhausted
    retry_state = {"calls": 0}

    def transient_500_then_ok(req, timeout=30):
        retry_state["calls"] += 1
        if retry_state["calls"] == 1:
            raise make_http_err(500, "Internal Server Error")
        return _FakeResp(json.dumps({"meta": {"results": {"total": 1}}, "results": [{"id": 99}]}).encode("utf-8"))

    ok_after_retry = fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", retries=3, sleep_base=0.005, use_cache=False, opener=transient_500_then_ok)
    check(retry_state["calls"] == 2 and ok_after_retry["meta"]["results"]["total"] == 1, "transient HTTP 500 retry success")

    raised_500 = False
    try:
        fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", retries=2, sleep_base=0.005, use_cache=False, opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(500, "Internal Server Error")))
    except RuntimeError:
        raised_500 = True
    check(raised_500, "exhausted HTTP 500 retries -> RuntimeError")

    # 5. Corrupt cached JSON -> RuntimeError
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        test_url = "https://api.fda.gov/drug/event.json?search=corrupt&limit=1"
        key = hashlib.sha256(test_url.encode("utf-8")).hexdigest()[:24]
        (tdir / f"{key}.json").write_text("{not valid json", encoding="utf-8")
        raised_cache = False
        try:
            fetch_json(test_url, use_cache=True, cache_dir=tdir)
        except RuntimeError:
            raised_cache = True
        check(raised_cache, "corrupt cached JSON -> RuntimeError")

    # 6. Comprehensive age-mapping & concordance tests across ALL six supported ICH E2B units (800-805)
    a_hr = classify_age_record("30", "805", "1")
    check(a_hr["age_stratum"] == "neonate_0_27d" and a_hr["expected_ich_agegroup"] == "1", "30 hours -> Neonate")
    a_27d = classify_age_record("27", "804", "1")
    check(a_27d["age_stratum"] == "neonate_0_27d" and a_27d["expected_ich_agegroup"] == "1", "27 days -> Neonate")
    a_28d = classify_age_record("28", "804", "2")
    check(a_28d["age_stratum"] == "infant_28d_12m" and a_28d["expected_ich_agegroup"] == "2", "28 days -> Infant")
    a_4w = classify_age_record("4", "803", "2")
    check(a_4w["age_stratum"] == "infant_28d_12m" and a_4w["expected_ich_agegroup"] == "2", "4 weeks -> Infant")
    a_24m = classify_age_record("24", "802", "3")
    check(a_24m["in_numeric_only_24m"] and a_24m["expected_ich_agegroup"] == "3" and not a_24m["is_older_age_at_event_gt24m_or_adult"], "24 months -> Child & <=24m")
    a_2y = classify_age_record("2", "801", "3")
    check(a_2y["in_numeric_only_24m"] and a_2y["expected_ich_agegroup"] == "3", "2 years -> Child & <=24m")
    a_18y = classify_age_record("18", "801", "5")
    check(a_18y["age_stratum"] == "adult_ge18y" and a_18y["expected_ich_agegroup"] == "5" and a_18y["is_adult_ge18"], "18 years -> Adult")
    a_65y = classify_age_record("65", "801", "6")
    check(a_65y["age_stratum"] == "adult_ge18y" and a_65y["expected_ich_agegroup"] == "6", "65 years -> Elderly")

    # 6b. Supported edge cases: large hours, fractional years/months, decades, and imprecise zeros
    check(classify_age_record("157788", "805", "5")["expected_ich_agegroup"] == "5", "157788 hours (18y) -> Adult (5)")
    check(classify_age_record("569790", "805", "6")["expected_ich_agegroup"] == "6", "569790 hours (65y) -> Elderly (6)")
    check(classify_age_record("0.05", "801", "1")["expected_ich_agegroup"] == "1", "0.05 year (~18.3d) -> Neonate (1)")
    check(classify_age_record("0.95", "802", "2")["expected_ich_agegroup"] == "2", "0.95 month (~28.9d) -> Infant (2)")
    check(classify_age_record("0.5", "802", "1")["expected_ich_agegroup"] == "1", "0.5 month (~15.2d) -> Neonate (1)")
    check(classify_age_record("1.5", "800", "4")["expected_ich_agegroup"] == "4", "1.5 decades (15y) -> Adolescent (4)")
    check(classify_age_record("6.5", "800", "6")["expected_ich_agegroup"] == "6", "6.5 decades (65y) -> Elderly (6)")

    a_zero_dec = classify_age_record("0", "800", "3")
    check(a_zero_dec["is_age_zero_decades"] and a_zero_dec["expected_ich_agegroup"] == "AMBIGUOUS_0DEC" and not a_zero_dec["in_numeric_only_24m"] and not a_zero_dec["in_recovered_pediatric_24m"], "0 decades ambiguous & excluded from <=24m")
    a_zero_yr = classify_age_record("0", "801", None)
    check(a_zero_yr["is_age_zero_years"] and a_zero_yr["expected_ich_agegroup"] == "AMBIGUOUS_0Y" and a_zero_yr["in_numeric_only_24m"] and not a_zero_yr["in_positive_numeric_24m"], "0 years ambiguous <1y")
    a_zero_mo = classify_age_record("0", "802", "1")
    check(a_zero_mo["is_age_zero_months"] and a_zero_mo["expected_ich_agegroup"] == "AMBIGUOUS_0M" and a_zero_mo["in_numeric_only_24m"] and not a_zero_mo["in_positive_numeric_24m"], "0 months ambiguous <1m")
    for u_fine in ("803", "804", "805"):
        az = classify_age_record("0", u_fine, "1")
        check(az["is_age_zero"] and not az["is_age_zero_years"] and az["age_stratum"] == "neonate_0_27d" and az["expected_ich_agegroup"] == "1", f"0 in unit {u_fine} -> Neonate (1)")

    # 6c. Unsupported unit codes & invalid ages raise ValueError explicitly
    for bad_args in [(5.0, "999", 10.0), (-1.0, "801", -365.25), (None, "801", None), (True, "801", 365.25)]:
        raised_val = False
        try:
            expected_ich_e11_agegroup(*bad_args)
        except ValueError:
            raised_val = True
        check(raised_val, f"Expected ValueError for {bad_args}")

    for age, unit in [("1", "999"), ("-1", "804"), ("NaN", "802")]:
        try:
            classify_age_record(age, unit, "2")
        except ValueError:
            check(True, f"Report parser rejects invalid age/unit {age}/{unit}")
        else:
            check(False, f"Report parser accepted invalid age/unit {age}/{unit}")
    check(not within_age_band(a_zero_dec["age_days"], a_zero_dec["zero_span_days"], 0, 60.875), "Zero decades excluded from infant vaccine band")
    for age, expected in [("0.0766598220396988365", "2"), ("0.0766598220396988364", "1")]:
        check(classify_age_record(age, "801", None)["expected_ich_agegroup"] == expected, f"Decimal boundary {age} years")

    # 6d. Concordance helper strictly separates exact match, compatible ambiguous zero, and discordant
    check(evaluate_age_concordance("2", "2")[0] == "exact", "exact match")
    check(evaluate_age_concordance("AMBIGUOUS_0Y", "2")[0] == "compatible_ambiguous", "0y compatible with Infant (not exact)")
    check(evaluate_age_concordance("AMBIGUOUS_0Y", "5")[0] == "discordant", "0y discordant with Adult")
    check(evaluate_age_concordance("AMBIGUOUS_0DEC", "3")[0] == "compatible_ambiguous", "0dec compatible with Child")
    check(evaluate_age_concordance("AMBIGUOUS_0M", "1")[0] == "compatible_ambiguous", "0m compatible with Neonate")
    check(evaluate_age_concordance("3", "1")[0] == "discordant", "Child vs Neonate discordant")

    # 7. Audited vaccine classifier tests
    check(classify_other_vaccine({"medicinalproduct": "HUMAN HEPATITIS B VIRUS IMMUNE GLOBULIN"}) == "non_vaccine", "HBIG excluded")
    check(classify_other_vaccine({"medicinalproduct": "FLUZONE HIGH-DOSE QUADRIVALENT"}) == "adult_only_vaccine", "HD Fluzone adult-only")
    check(classify_other_vaccine({"medicinalproduct": "Shringrix"}) == "adult_only_vaccine", "Shingrix adult-only")
    check(classify_other_vaccine({"medicinalproduct": "RECOMBINANT RSV GLYCOPROTEIN F ANTIGEN (RSVPREFFF)"}) == "adult_rsv_vaccine", "RSVpreF adult RSV")
    check(classify_other_vaccine({"medicinalproduct": "Moderna COVID 23-24(6m-11y)PF"}) == "pediatric_eligible_vaccine", "Moderna ped COVID included")
    check(classify_other_vaccine({"medicinalproduct": "HEP B VAX"}) == "pediatric_eligible_vaccine", "HEP B VAX included")
    check(classify_other_vaccine({"medicinalproduct": "Hep B"}) == "pediatric_eligible_vaccine", "Hep B exact included")
    check(classify_other_vaccine({"medicinalproduct": "HIBOR"}) == "non_vaccine", "HIBOR excluded")

    # 8. Audited error PT tests
    for pt in ("Wrong dose", "Incorrect product administration duration", "Drug administered in wrong device", "Incorrect dosage administered", "Wrong patient received product", "Product dispensing issue"):
        check(any(kw in pt.lower() for kw in MED_ERROR_KEYWORDS), f"Missing error PT: {pt}")

    # 9. Small-sample duration labeling tests (median_iqr_str)
    check("NA" in median_iqr_str([], 5)[2], "empty duration -> NA")
    check("single value" in median_iqr_str([7], 1)[2] and "IQR" not in median_iqr_str([7], 1)[2], "n=1 -> single value")
    check("range 11.0–27.0" in median_iqr_str([11, 27], 4)[2] and "IQR" not in median_iqr_str([11, 27], 4)[2], "n=2 -> range")
    check("range 7.0–27.0" in median_iqr_str([7, 11, 27], 5)[2] and "IQR" not in median_iqr_str([7, 11, 27], 5)[2], "n=3 -> range")
    check("IQR" in median_iqr_str([1, 5, 10, 20], 4)[2], "n>=4 -> IQR")

    # 10. Sample cross-product OR + conditional exact CI, disjointness enforcement, and union-find linkage tests
    orv, lo, hi, pv = fisher_or_ci(5, 770, 0, 1030)
    check(math.isinf(orv) and math.isinf(hi) and abs(lo - 1.221) < 0.005 and pv < 0.02, "Tier 1 exact CI")
    orv2, lo2, hi2, pv2 = fisher_or_ci(35, 10, 0, 36)
    check(math.isinf(orv2) and math.isinf(hi2) and abs(lo2 - 24.878) < 0.005 and abs(pv2 - 3.956e-14) < 1e-16, "Disjoint dyspnoea vs Tier 2")
    raised_disj = False
    try:
        _check_disjoint_ids("overlap_test", {"A", "B"}, {"B", "C"})
    except RuntimeError:
        raised_disj = True
    check(raised_disj, "disjointness guard raises RuntimeError on overlap")
    rmap, mcl = build_union_find_clusters(["1", "2", "3", "4"], [("2", "1"), ("3", "2")])
    check(rmap["1"] == rmap["2"] == rmap["3"] == "1" and rmap["4"] == "4" and mcl == [["1", "2", "3"]], "union-find clustering")

    print(f"SELF_TEST_PASS: {passed}/{passed} offline unit checks passed (OpenFDA payload/retry/cache, 6-unit age/concordance, vaccine, error-PT, duration, exact-CI, disjointness, clustering).")


def main() -> None:
    parser = argparse.ArgumentParser(description="OpenFDA FAERS and FDA label reporting-quality audit for nirsevimab.")
    parser.add_argument("--self-test", action="store_true", help="Run offline unit tests.")
    parser.add_argument("--no-cache", action="store_true", help="Force live OpenFDA API requests without reading local cache.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    use_cache = not args.no_cache
    event_meta, records, clause_counts = fetch_all_nirsevimab_records(use_cache=use_cache)
    label_meta, label_rec = fetch_beyfortus_label(use_cache=use_cache)
    report_rows, nirs_drug_entries, raw_pt_occurrences = parse_report_rows(records)
    summary = export_all_tables(
        event_meta=event_meta,
        label_meta=label_meta,
        label_rec=label_rec,
        clause_counts=clause_counts,
        report_rows=report_rows,
        nirs_drug_entries=nirs_drug_entries,
        raw_pt_occurrences=raw_pt_occurrences,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
