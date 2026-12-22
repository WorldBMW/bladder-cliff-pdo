"""
03a_prep_gse103990.py
Prepare GSE103990 (Lee et al. 2018, Cell) PDO inputs from raw files:
  1. series matrix -> MS column code  ->  organoid line name (SCBO-X) mapping.
     Only organoid-passage samples (title matches "_orgP") are kept; tumor
     samples are excluded (drug response was measured in organoids).
  2. Supplementary Table S3 (NIHMS950569-supplement-9.xlsx) -> mean AUC per
     (drug, line), clipped to [0.01, 0.99] so cliff()'s logit stays finite.

Outputs (in data/raw/geo/GSE103990/):
  GSE103990_ms_to_line.csv     cols: ms,line
  GSE103990_drug_response.csv  cols: sample,drug,auc   (sample = SCBO line)

Run:  python scripts/03a_prep_gse103990.py
"""
import gzip
import re
from pathlib import Path
from collections import defaultdict

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DIR = PROJECT_ROOT / "data" / "raw" / "geo" / "GSE103990"
SERIES = DIR / "GSE103990_series_matrix.txt.gz"
XLSX = DIR / "NIHMS950569-supplement-9.xlsx"
OUT_MAP = DIR / "GSE103990_ms_to_line.csv"
OUT_DRUG = DIR / "GSE103990_drug_response.csv"

CLIP_LO, CLIP_HI = 0.01, 0.99


def _split_quoted(line: str):
    # series matrix rows: tab-separated, values double-quoted
    parts = line.rstrip("\n").split("\t")
    return [p.strip().strip('"') for p in parts]


def parse_series(path):
    titles = []
    ms_vals = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_title\t"):
                titles = _split_quoted(ln)[1:]
            elif ln.startswith("!Sample_description\t"):
                vals = _split_quoted(ln)[1:]
                # the MS-code line is the one whose first value looks like MS\d+
                if vals and re.match(r"^MS\d+$", vals[0]):
                    ms_vals = vals
    assert titles, "no !Sample_title found"
    assert ms_vals, "no MS-code !Sample_description line found"
    assert len(titles) == len(ms_vals), \
        f"title/ms length mismatch {len(titles)} vs {len(ms_vals)}"
    pairs = []
    for title, ms in zip(titles, ms_vals):
        if "_orgP" not in title:
            continue  # keep only organoid-passage samples
        line = re.sub(r"_orgP.*$", "", title)
        pairs.append((ms, line))
    return pairs


def parse_drug_table(path):
    import openpyxl
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb[wb.sheetnames[0]]
    rows = list(ws.iter_rows(min_row=3, values_only=True))  # row1=title, row2=header
    agg = defaultdict(list)
    for r in rows:
        if r[0] is None or r[1] is None or r[4] is None:
            continue
        drug, line = str(r[0]).strip(), str(r[1]).strip()
        try:
            auc = float(r[4])
        except (TypeError, ValueError):
            continue
        agg[(drug, line)].append(auc)
    out = []
    for (drug, line), vals in agg.items():
        auc = sum(vals) / len(vals)
        auc = max(CLIP_LO, min(CLIP_HI, auc))
        out.append((line, drug, round(auc, 6)))
    out.sort(key=lambda x: (x[1], x[0]))
    return out


def main():
    pairs = parse_series(SERIES)
    OUT_MAP.write_text("ms,line\n" + "\n".join(f"{ms},{line}" for ms, line in pairs) + "\n",
                       encoding="utf-8")
    lines = sorted(set(line for _, line in pairs))
    print(f"[map] {len(pairs)} organoid samples -> {len(lines)} lines: {lines}")

    drugs = parse_drug_table(XLSX)
    OUT_DRUG.write_text("sample,drug,auc\n" + "\n".join(f"{s},{d},{a}" for s, d, a in drugs) + "\n",
                        encoding="utf-8")
    print(f"[drug] {len(drugs)} (line,drug) AUC pairs across "
          f"{len(set(d for _, d, _ in drugs))} drugs / "
          f"{len(set(s for s, _, _ in drugs))} lines")
    print("  sample of drugs:", sorted(set(d for _, d, _ in drugs))[:8], "...")
    print("wrote", OUT_MAP.name, "and", OUT_DRUG.name)


if __name__ == "__main__":
    main()
