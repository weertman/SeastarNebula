#!/usr/bin/env python3
"""Build the cleaned settlement-experiment details table from the source Table X.

The source text is a line-oriented export from the draft table. This script
turns it into a clean CSV under ``data/settlement_experiments/`` and a
publication-facing CSV/Markdown copy under ``outputs/publication_figures/``.
"""
from __future__ import annotations

from pathlib import Path
import sys
import zipfile
from xml.sax.saxutils import escape

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import settlement_experiments as settle  # noqa: E402

SOURCE = settle.TABLE_X_SOURCE
DATA_OUT = settle.EXPERIMENTAL_DETAILS_CSV
SUPP_DIR = PROJECT_ROOT / "outputs" / "publication_figures" / "supplemental_tables"
SUPP_CSV = SUPP_DIR / "table_settlement_experimental_details.csv"
SUPP_MD = SUPP_DIR / "table_settlement_experimental_details.md"
SUPP_DOCX = SUPP_DIR / "Table1_settlement_experiment_details.docx"

COLUMNS = [
    "experiment_number",
    "fertilization_date",
    "cross",
    "rearing_temp_c",
    "exposure_date_dpf",
    "treatments",
    "reps_per_treatment",
    "larvae_per_rep",
    "exposure_volume_ml",
]

PUBLICATION_COLUMNS = {
    "experiment_number": "Exp.",
    "fertilization_date": "Fertilization date",
    "cross": "Cross",
    "rearing_temp_c": "Rearing temp (°C)",
    "exposure_date_dpf": "Exposure age (dpf)",
    "treatments": "Treatments / exposures",
    "reps_per_treatment": "Reps per treatment",
    "larvae_per_rep": "Larvae per rep",
    "exposure_volume_ml": "Exposure volume (mL)",
}


def _collapse_multiline_source(lines: list[str]) -> list[str]:
    """Collapse known wrapped cells from the line-oriented table export."""
    rows: list[str] = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        if line in {"1F x 3M", "4F x 7M"} and i + 1 < len(lines) and lines[i + 1].strip().startswith("("):
            rows.append(f"{line} {lines[i + 1].strip()}")
            i += 2
            continue
        if line == "9-11" and i + 1 < len(lines) and lines[i + 1].strip().startswith("("):
            rows.append(f"{line} {lines[i + 1].strip()}")
            i += 2
            continue
        rows.append(line)
        i += 1
    return rows


def parse_table_x(source: Path = SOURCE) -> pd.DataFrame:
    """Parse the Table X text export into one row per experiment."""
    lines = source.read_text(encoding="utf-8").splitlines()
    collapsed = _collapse_multiline_source(lines)

    try:
        start = collapsed.index("1")
    except ValueError as exc:
        raise ValueError(f"Could not find first experiment row in {source}") from exc

    data = collapsed[start:]
    if len(data) % len(COLUMNS) != 0:
        raise ValueError(
            f"Unexpected Table X field count: {len(data)} values for {len(COLUMNS)} columns."
        )

    records = []
    for i in range(0, len(data), len(COLUMNS)):
        chunk = data[i:i + len(COLUMNS)]
        records.append(dict(zip(COLUMNS, chunk)))

    df = pd.DataFrame(records)
    df["experiment_number"] = df["experiment_number"].astype(int)
    for col in ["reps_per_treatment", "larvae_per_rep", "exposure_volume_ml"]:
        df[col] = pd.to_numeric(df[col], errors="raise").astype(int)
    return df


def _markdown_table(df: pd.DataFrame) -> str:
    """Return a simple GitHub-style Markdown table without extra dependencies."""
    headers = list(df.columns)
    rows = [[str(value) for value in row] for row in df.to_numpy()]
    widths = [len(header) for header in headers]
    for row in rows:
        widths = [max(width, len(value)) for width, value in zip(widths, row)]

    def fmt_row(values: list[str]) -> str:
        return "| " + " | ".join(value.ljust(width) for value, width in zip(values, widths)) + " |"

    separator = "| " + " | ".join("-" * width for width in widths) + " |"
    return "\n".join([fmt_row(headers), separator, *(fmt_row(row) for row in rows)])


def write_markdown_table(df: pd.DataFrame, path: Path) -> None:
    """Write a compact Markdown copy for manuscript/review drafting."""
    lines = [
        "# Settlement experiment details",
        "",
        _markdown_table(df),
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def write_docx_table(df: pd.DataFrame, path: Path) -> None:
    """Write a standalone Word table for direct manuscript copy/paste."""
    namespace = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"

    def paragraph(text: str, *, bold: bool = False, italic: bool = False) -> str:
        run_properties = ("<w:b/>" if bold else "") + ("<w:i/>" if italic else "")
        return (
            "<w:p><w:r><w:rPr>"
            + run_properties
            + "</w:rPr><w:t>"
            + escape(text)
            + "</w:t></w:r></w:p>"
        )

    def cell(text: object, *, header: bool = False) -> str:
        properties = '<w:shd w:fill="EAEAEA"/>' if header else ""
        run_properties = "<w:b/>" if header else ""
        return (
            "<w:tc><w:tcPr>"
            + properties
            + "</w:tcPr><w:p><w:r><w:rPr>"
            + run_properties
            + "</w:rPr><w:t>"
            + escape(str(text))
            + "</w:t></w:r></w:p></w:tc>"
        )

    rows = ["<w:tr>" + "".join(cell(column, header=True) for column in df.columns) + "</w:tr>"]
    rows.extend(
        "<w:tr>" + "".join(cell(value) for value in row) + "</w:tr>"
        for row in df.itertuples(index=False, name=None)
    )
    table_properties = (
        '<w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="0" w:type="auto"/>'
        '<w:tblBorders><w:top w:val="single" w:sz="4" w:color="777777"/>'
        '<w:left w:val="single" w:sz="4" w:color="777777"/>'
        '<w:bottom w:val="single" w:sz="4" w:color="777777"/>'
        '<w:right w:val="single" w:sz="4" w:color="777777"/>'
        '<w:insideH w:val="single" w:sz="4" w:color="777777"/>'
        '<w:insideV w:val="single" w:sz="4" w:color="777777"/></w:tblBorders></w:tblPr>'
    )
    body = (
        paragraph("Table 1. Experimental details for the four reported settlement experiments.", bold=True)
        + paragraph(
            "MFSW, membrane-filtered seawater; dpf, days post-fertilization.",
            italic=True,
        )
        + "<w:tbl>"
        + table_properties
        + "".join(rows)
        + "</w:tbl>"
    )
    document_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<w:document xmlns:w="{namespace}"><w:body>{body}'
        '<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
        '<w:pgMar w:top="720" w:right="720" w:bottom="720" w:left="720"/>'
        "</w:sectPr></w:body></w:document>"
    )
    content_types = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
</Types>"""
    relationships = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("[Content_Types].xml", content_types)
        archive.writestr("_rels/.rels", relationships)
        archive.writestr("word/document.xml", document_xml)


def publication_table(df: pd.DataFrame) -> pd.DataFrame:
    """Return the publication-facing table with SeastarNebula-readable headers."""
    public_df = df.rename(columns=PUBLICATION_COLUMNS)[list(PUBLICATION_COLUMNS.values())].copy()
    public_df["Cross"] = public_df["Cross"].str.replace(" x ", " × ", regex=False)
    public_df["Treatments / exposures"] = public_df["Treatments / exposures"].str.replace("50 %", "50%", regex=False)
    return public_df


def main() -> None:
    settle.ensure_settlement_dirs()
    SUPP_DIR.mkdir(parents=True, exist_ok=True)
    if SOURCE.exists():
        df = parse_table_x()
        DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(DATA_OUT, index=False)
    else:
        df = settle.load_experimental_details(DATA_OUT)
    public_df = publication_table(df)
    public_df.to_csv(SUPP_CSV, index=False)
    write_markdown_table(public_df, SUPP_MD)
    write_docx_table(public_df, SUPP_DOCX)
    print(f"Wrote {len(df)} settlement experiment rows")
    print(f"  {DATA_OUT}")
    print(f"  {SUPP_CSV}")
    print(f"  {SUPP_MD}")
    print(f"  {SUPP_DOCX}")


if __name__ == "__main__":
    main()
