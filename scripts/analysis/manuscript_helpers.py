"""Shared helpers for submitted analyses, with no exploratory entrypoints."""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.utils.dataframe import dataframe_to_rows

ROOT = Path(__file__).resolve().parents[2]

PRIMARY = ["r_direct_population", "r_direct_avg_NTC", "sqrt_var_ratio_population_direct"]

Z = 1.959963984540054

CATEGORIES = ["Anthropometric", "Biomarkers", "Cognition and Education", "Socioeconomic",
              "Fertility and Sexual Development", "Health", "Personality, Well-Being and Skills",
              "Psychiatric", "Substance use"]

SHORT_NAMES = {"Educational Attainment": "Educational attainment", "Age-at-menarche": "Age at menarche",
               "Blood pressure (systolic)": "Systolic blood pressure",
               "Blood pressure (diastolic)": "Diastolic blood pressure"}

def read(path, matrix=False):
    return pd.read_csv(path, sep="\t", index_col=0 if matrix else None, float_precision="round_trip")

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")

def singular_dn(matrix):
    matrix = np.asarray(matrix, dtype=float)
    if matrix.shape != (2, 2) or not np.isfinite(matrix).all():
        raise ValueError("Expected a finite full-fit 2x2 D/NTC covariance")
    scale = np.sqrt(np.maximum(np.diag(matrix), np.finfo(float).tiny))
    eigenvalues = np.linalg.eigvalsh(matrix / np.outer(scale, scale))
    return bool(eigenvalues[0] <= 1e-8 * max(eigenvalues[-1], 1e-12))

def collect_empirical(base):
    data = read(base / "empirical_results.tsv")
    assert len(data) == 34 and data.phenotype_code.nunique() == 34
    singular = []
    for row in data.itertuples():
        path = base / "phenotypes" / row.phenotype_code / "meta_v2_old_finn_ukb_covariance.tsv"
        dn = read(path, matrix=True).loc[["direct", "avg_NTC"], ["direct", "avg_NTC"]]
        singular.append(singular_dn(dn))
    np.testing.assert_array_equal(singular, data.dn_covariance_boundary)
    data["full_dn_singular"] = singular
    data["eligible_effective_n"] = data.n_eff_median_direct >= 5000
    data["all_display_estimates_and_ses_finite"] = np.isfinite(data[[c for m in PRIMARY for c in (m, m + "_se")]]).all(axis=1)
    data["include_in_figure"] = data.eligible_effective_n & ~data.full_dn_singular & data.all_display_estimates_and_ses_finite
    reasons = []
    for row in data.itertuples():
        reason = []
        if not row.eligible_effective_n:
            reason.append("Original median DGE effective N < 5000")
        if row.full_dn_singular:
            reason.append("Singular full-sample DGE/average-NTC covariance")
        if not row.all_display_estimates_and_ses_finite:
            reason.append("Undefined displayed estimate or SE")
        reasons.append("; ".join(reason))
    data["exclusion_reason"] = reasons
    included = data.loc[data.include_in_figure].copy()
    included["category"] = pd.Categorical(included.category, categories=CATEGORIES, ordered=True)
    included = included.sort_values(["category", "n_eff_median_direct"], ascending=[True, False])
    assert len(included) == 24 and data.eligible_effective_n.sum() == 32
    return included, data.loc[~data.include_in_figure].copy()

def sqrt_ratio(numerator, denominator):
    numerator, denominator = np.broadcast_arrays(
        np.asarray(numerator, dtype=float), np.asarray(denominator, dtype=float)
    )
    valid = np.isfinite(numerator) & np.isfinite(denominator)
    valid &= (numerator > 0) & (denominator > 0)
    result = np.full(numerator.shape, np.nan)
    np.sqrt(np.divide(numerator, denominator, out=result, where=valid), out=result)
    return result

def jackknife_se(values):
    values = np.asarray(values, dtype=float)
    if len(values) < 2 or not np.isfinite(values).all():
        return np.nan
    return float(np.sqrt((len(values) - 1) / len(values) * np.sum((values - values.mean()) ** 2)))

def excel(path, sheets):
    workbook = Workbook()
    workbook.remove(workbook.active)
    for name, frame in sheets.items():
        sheet = workbook.create_sheet(name[:31])
        if frame.empty:
            sheet.append(['No completed results available'])
            continue
        frame = frame.replace([np.inf, -np.inf], ['infinity', '-infinity'])
        frame = frame.astype(object).where(frame.notna(), None)
        for row in dataframe_to_rows(frame, index=False, header=True):
            sheet.append(row)
        sheet.freeze_panes = 'B2'
        sheet.auto_filter.ref = sheet.dimensions
        for cell in sheet[1]:
            cell.font = Font(bold=True, color='FFFFFF')
            cell.fill = PatternFill('solid', fgColor='365F78')
            cell.alignment = Alignment(wrap_text=True, vertical='top')
        for col in range(1, sheet.max_column + 1):
            sheet.column_dimensions[get_column_letter(col)].width = 23 if name != 'Evidence and constraints' else 48
        for row in sheet.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = Alignment(wrap_text=True, vertical='top')
                if isinstance(cell.value, float):
                    cell.number_format = '0.0000'
        if name == 'Evidence and constraints':
            for row in range(2, sheet.max_row + 1):
                sheet.row_dimensions[row].height = 90
    workbook.save(path)

DISPLAY_NAMES = {
    "height": "Height",
    "bmi": "BMI",
    "ea": "Educational attainment",
    "adhd": "ADHD",
    "nonhdl": "Non-HDL cholesterol",
    "nchildren": "Number of children",
    "hdl": "HDL cholesterol",
    "aafb": "Age at first birth (women)",
    "health": "Self-rated health",
    "bps": "Blood pressure (systolic)",
    "bpd": "Blood pressure (diastolic)",
    "neuroticism": "Neuroticism",
    "depsymp": "Depressive symptoms",
    "swb": "Subjective well-being",
    "migraine": "Migraine",
    "dpw": "Drinks per week",
    "hayfever": "Allergic rhinitis",
    "agemenarche": "Age at menarche",
    "fev": "FEV1",
    "cpd": "Cigarettes per day",
    "eversmoker": "Ever-smoker",
    "morningperson": "Morning person",
    "hhincome": "Household income",
    "cognition": "Cognitive performance",
    "depression": "Depression",
    "hypertension": "Hypertension",
    "asthma": "Asthma",
    "eczema": "Eczema",
    "nearsight": "Myopia",
    "income": "Individual income",
    "extraversion": "Extraversion",
    "aud": "Alcohol use disorder",
    "copd": "COPD",
    "cannabis": "Cannabis",
}

DISPLAY_ORDER = [
    "height",
    "depression",
    "bmi",
    "eversmoker",
    "nchildren",
    "aafb",
    "hypertension",
    "eczema",
    "asthma",
    "ea",
    "migraine",
    "nonhdl",
    "hdl",
    "bps",
    "bpd",
    "neuroticism",
    "fev",
    "health",
    "depsymp",
    "nearsight",
    "hayfever",
    "morningperson",
    "hhincome",
    "aud",
    "cognition",
    "copd",
    "income",
    "swb",
    "agemenarche",
    "dpw",
    "cpd",
    "adhd",
    "cannabis",
    "extraversion",
]
