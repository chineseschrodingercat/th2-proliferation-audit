"""Assemble the Communications Biology submission package from the Markdown sources.

Inputs (this folder): S09_Manuscript_source.md, S09_Supplementary_source.md, verified_references.tsv.
Outputs (Manuscript/): S09_Manuscript_v0.1, S09_Blinded_v0.1 and S09_Supplementary_Information_v0.1
as .docx and .pdf, Source_Data.xlsx and Source_Data/README.md; word_counts.json in this folder.

    python3 build_manuscript.py            # build everything
    python3 build_manuscript.py --no-pdf   # skip LibreOffice conversion
"""

import argparse
import csv
import json
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


WORK = Path(__file__).resolve().parent
ROOT = WORK.parents[1]
MS = ROOT / "Manuscript"
RESULTS = ROOT / "Results"
REFS = {r["key"]: r for r in csv.DictReader((WORK / "verified_references.tsv").open(encoding="utf-8-sig"), delimiter="\t")}
CITE = re.compile(r"\s?\[(@[^\[\]]+)\]")
NAMES = {"manuscript": "S09_Manuscript_v0.1", "blinded": "S09_Blinded_v0.1",
         "supplement": "S09_Supplementary_Information_v0.1"}
GITHUB_URL = "https://github.com/chineseschrodingercat/th2-proliferation-audit"
AUTHOR_BLOCK = (
    "Minhao Liu^1\\*^\n\n"
    "^1^Department of Chemistry and Biochemistry, Texas Tech University, Lubbock, TX 79409, USA\n\n"
    "\\*Correspondence: minhliu@ttu.edu"
)
LLM_DISCLOSURE = (
    "\n\n### Use of large language models\n\n"
    "Large language model assistants (OpenAI Codex, Anthropic Claude and Google Gemini) were used under the author's direction "
    "to assist with analysis-script drafting, protocol planning, manuscript editing and figure-layout refinement. "
    "All reported numerical results were computed directly by the archived Python and R workflows from checksummed public inputs, "
    "verified against the frozen source tables and approved by the author, who takes full responsibility for the content."
)
CODE_AVAIL_PUBLIC = (
    f"All Python and R analysis scripts, input manifests with SHA-256 checksums, frozen protocol lock files, "
    f"replay and verification records, and figure- and manuscript-assembly scripts are publicly available on GitHub "
    f"([{GITHUB_URL}]({GITHUB_URL}), release v1.0.0) and are also provided with this article as Supplementary Software 1."
)
END_NOTES = (
    "## Acknowledgements\n\n"
    "The author thanks the investigators, consortia and patients who generated and made publicly available the transcriptomic, "
    "single-cell, perturbation and clinical cohorts reanalysed in this study, including TCGA, DepMap, GEO, CELLxGENE, BioStudies, "
    "cBioPortal, DICE and MSigDB. This research received no specific grant from any funding agency in the public, commercial "
    "or not-for-profit sectors.\n\n"
    "## Author contributions\n\n"
    "M.L. conceived the study, designed and locked the analysis protocols, directed and verified all computational analyses, "
    "interpreted the results, prepared the figures and wrote and approved the final manuscript.\n\n"
    "## Competing interests\n\n"
    "The author declares no competing interests.\n\n"
    "## Funding\n\n"
    "This work received no external funding."
)


# --------------------------------------------------------------------------- citations

def compress(numbers):
    out, i = [], 0
    while i < len(numbers):
        j = i
        while j + 1 < len(numbers) and numbers[j + 1] == numbers[j] + 1:
            j += 1
        out.append(f"{numbers[i]}\u2060–\u2060{numbers[j]}" if j - i >= 2 else ",".join(map(str, numbers[i:j + 1])))
        i = j + 1
    return ",".join(out)


def number(text, order):
    def repl(match):
        idx = []
        for key in [k.strip().lstrip("@") for k in match[1].split(";")]:
            row = REFS[key]
            key = row["alias_of"] or key
            order.setdefault(key, len(order) + 1)
            idx.append(order[key])
        return "^" + compress(sorted(set(idx))) + "^"
    return CITE.sub(repl, text)


def reference_list(order):
    lines = []
    for key, i in order.items():
        r = REFS[key]
        text = r["formatted"].strip()
        url = r["url"].strip()
        if url and url in text:
            text = text.replace(url, f"<{url}>")
        lines.append(f"{i}. {text}")
    return "\n".join(lines)


# --------------------------------------------------------------------------- manuscript assembly

def split_manuscript(src):
    title_line, rest = src.split("\n", 1)
    body, legends = rest.split("## Figure legends", 1)
    return title_line.lstrip("# ").strip(), body.strip(), legends.strip()


def figure_blocks(legends):
    blocks = re.split(r"(?m)^### ", legends)[1:]
    out = []
    for block in blocks:
        head, text = block.split("\n", 1)
        n = re.match(r"Fig\. (\d+) \| (.+)", head)
        out.append((int(n[1]), n[2].strip(), text.strip()))
    assert [b[0] for b in out] == list(range(1, len(out) + 1))
    return out


def figures_md(blocks, width=6.5):
    parts = []
    for n, title, text in blocks:
        parts.append(f"### Figure {n} | {title}\n\n![](<Figures/Figure_{n}.png>){{width={width}in}}\n\n{text}")
    return "## Figure legends\n\n" + "\n\n".join(parts)


def word_count(md):
    md = CITE.sub("", md)
    md = re.sub(r"\^[^^]+\^", "", md)
    md = re.sub(r"(?m)^#+ .*$", "", md)
    return len(re.findall(r"\S+", md))


# --------------------------------------------------------------------------- docx styling

def add_line_numbers(section):
    sect = section._sectPr
    for old in sect.findall(qn("w:lnNumType")):
        sect.remove(old)
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    ln.set(qn("w:distance"), "300")
    anchor = sect.find(qn("w:pgBorders"))
    if anchor is None:
        anchor = sect.find(qn("w:pgMar"))
    anchor.addnext(ln)


def style_docx(path, line_numbers):
    doc = Document(path)
    for prop in ("author", "last_modified_by", "subject", "keywords", "comments"):
        setattr(doc.core_properties, prop, "")
    doc.core_properties.title = doc.paragraphs[0].text
    for section in doc.sections:
        section.page_width, section.page_height = Inches(8.5), Inches(11)
        section.top_margin = section.bottom_margin = Inches(1)
        section.left_margin = section.right_margin = Inches(1)
        footer = section.footer.paragraphs[0]
        footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
        fppr = footer._p.get_or_add_pPr()
        fppr.append(OxmlElement("w:suppressLineNumbers"))
        field = OxmlElement("w:fldSimple")
        field.set(qn("w:instr"), "PAGE")
        footer._p.append(field)
        if line_numbers:
            add_line_numbers(section)
    styles = {s.name: s for s in doc.styles}
    for style in doc.styles:
        if style.type not in (1, 2):
            continue
        style.font.name = "Times New Roman"
        fonts = style.element.get_or_add_rPr().get_or_add_rFonts()
        for name in ("asciiTheme", "hAnsiTheme", "eastAsiaTheme", "cstheme"):
            fonts.attrib.pop(qn(f"w:{name}"), None)
        fonts.set(qn("w:eastAsia"), "Times New Roman")
        style.font.color.rgb = RGBColor(0, 0, 0)
    for name in ("Normal", "Body Text", "First Paragraph", "Compact"):
        if name in styles:
            s = styles[name]
            s.font.size = Pt(11)
            s.paragraph_format.line_spacing = 1.5
            s.paragraph_format.space_after = Pt(6)
            s.paragraph_format.space_before = Pt(0)
    for level, size in [(1, 14), (2, 13), (3, 11.5), (4, 11)]:
        s = styles[f"Heading {level}"]
        s.font.size = Pt(size)
        s.font.bold = True
        s.font.italic = False
        s.paragraph_format.keep_with_next = True
        s.paragraph_format.space_before = Pt(12 if level < 3 else 9)
        s.paragraph_format.space_after = Pt(4)
        s.paragraph_format.line_spacing = 1.15
    title = styles["Title"]
    title.font.size = Pt(17)
    title.font.bold = True
    title.paragraph_format.space_after = Pt(14)
    title.paragraph_format.line_spacing = 1.15
    for border in title.element.xpath("./w:pPr/w:pBdr/w:bottom"):
        border.set(qn("w:val"), "nil")
    doc.paragraphs[0].style = title

    for p in doc.paragraphs[1:5]:
        t = p.text.strip()
        if t.startswith(("Minhao Liu", "1Department of Chemistry", "*Correspondence:")):
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(10 if t.startswith("*Correspondence:") else 3)
            for run in p.runs:
                run.font.size = Pt(10.5 if not t.startswith("Minhao Liu") else 11.5)
                if t.startswith("Minhao Liu"):
                    run.bold = True

    in_refs, in_legends, after_figure = False, False, False
    for p in doc.paragraphs:
        txt = p.text.strip()
        if p.style.name.startswith("Heading"):
            in_refs = txt in ("References", "Supplementary References")
            in_legends = txt == "Figure legends"
            if in_refs or in_legends or txt == "Acknowledgements":
                p.paragraph_format.page_break_before = True
            if re.match(r"Figure \d+ \|", txt):
                p.paragraph_format.page_break_before = not txt.startswith("Figure 1 |")
            if re.match(r"Supplementary (Table|Fig\.) \d", txt):
                p.paragraph_format.page_break_before = True
            continue
        if p._p.xpath(".//w:drawing"):
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.line_spacing = 1.0
            after_figure = True
            continue
        if in_refs and txt:
            p.paragraph_format.line_spacing = 1.08 if not line_numbers else 1.12
            p.paragraph_format.space_after = Pt(1.5 if not line_numbers else 2.8)
            p.paragraph_format.keep_together = True
            for run in p.runs:
                run.font.size = Pt(9.0 if not line_numbers else 10)
        elif (in_legends or after_figure) and txt:
            p.paragraph_format.line_spacing = 1.15
            for run in p.runs:
                run.font.size = Pt(10)
    for table in doc.tables:
        ncols = len(table.columns)
        hdr = [c.text.strip() for c in table.rows[0].cells] if table.rows else []
        if ncols == 8:
            widths_in = [0.46, 1.84, 0.56, 0.52, 0.44, 0.98, 0.85, 0.85]
            fsize = 8.0
        elif ncols == 2:
            widths_in = [1.55, 4.95]
            fsize = 8.5
        elif ncols == 3 and hdr and hdr[0] == "Analysis":
            widths_in = [1.30, 3.10, 2.10]
            fsize = 8.3
        elif ncols == 3 and hdr and hdr[0] == "Tumour cohort":
            widths_in = [1.55, 0.95, 4.00]
            fsize = 8.5
        elif ncols == 3 and hdr and hdr[0] == "Resource / Cohort":
            widths_in = [1.80, 2.15, 2.55]
            fsize = 8.2
        elif ncols == 3 and hdr and hdr[0] == "Category":
            widths_in = [1.55, 1.05, 3.90]
            fsize = 8.5
        elif ncols == 3:
            widths_in = [1.55, 1.35, 3.60]
            fsize = 8.5
        else:
            widths_in = [6.5 / ncols] * ncols
            fsize = 8.5
        table.autofit = False
        tblpr = table._tbl.tblPr
        for old in tblpr.findall(qn("w:tblW")) + tblpr.findall(qn("w:tblLayout")) + tblpr.findall(qn("w:tblCellMar")) + tblpr.findall(qn("w:tblBorders")):
            tblpr.remove(old)
        tblw = OxmlElement("w:tblW")
        tblw.set(qn("w:w"), str(int(round(sum(widths_in) * 1440))))
        tblw.set(qn("w:type"), "dxa")
        tblpr.append(tblw)
        layout = OxmlElement("w:tblLayout")
        layout.set(qn("w:type"), "fixed")
        tblpr.append(layout)
        cellmar = OxmlElement("w:tblCellMar")
        for side, val in [("top", 28), ("bottom", 28), ("left", 50), ("right", 50)]:
            m = OxmlElement(f"w:{side}")
            m.set(qn("w:w"), str(val))
            m.set(qn("w:type"), "dxa")
            cellmar.append(m)
        tblpr.append(cellmar)
        grid = table._tbl.tblGrid
        if grid is not None:
            for old in list(grid):
                grid.remove(old)
            for w_in in widths_in:
                gc = OxmlElement("w:gridCol")
                gc.set(qn("w:w"), str(int(round(w_in * 1440))))
                grid.append(gc)
        for i, row in enumerate(table.rows):
            trpr = row._tr.get_or_add_trPr()
            trpr.append(OxmlElement("w:cantSplit"))
            if i == 0:
                trpr.append(OxmlElement("w:tblHeader"))
            for j, cell in enumerate(row.cells):
                tcpr = cell._tc.get_or_add_tcPr()
                for old in tcpr.findall(qn("w:tcW")):
                    tcpr.remove(old)
                tcw = OxmlElement("w:tcW")
                tcw.set(qn("w:w"), str(int(round(widths_in[j] * 1440))))
                tcw.set(qn("w:type"), "dxa")
                tcpr.append(tcw)
                for para in cell.paragraphs:
                    para.paragraph_format.space_before = Pt(1)
                    para.paragraph_format.space_after = Pt(1)
                    para.paragraph_format.line_spacing = 1.03
                    for run in para.runs:
                        run.font.size = Pt(fsize)
                        if i == 0:
                            run.bold = True
        borders = OxmlElement("w:tblBorders")
        for edge in ("top", "bottom", "insideH"):
            el = OxmlElement(f"w:{edge}")
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), "4")
            el.set(qn("w:color"), "808080")
            borders.append(el)
        tblpr.append(borders)
    doc.save(path)


def export(name, md, line_numbers=True):
    src = WORK / f"{name}.md"
    src.write_text(md.strip() + "\n", encoding="utf-8")
    out = MS / f"{name}.docx"
    subprocess.run(["pandoc", str(src), "-f", "markdown+superscript+subscript-implicit_figures", "-t", "docx",
                    "--resource-path", str(MS), "-o", str(out)], check=True)
    style_docx(out, line_numbers)
    return out


def export_editorial(stem):
    md_path = MS / f"{stem}.md"
    out = MS / f"{stem}.docx"
    subprocess.run(["pandoc", str(md_path), "-f", "markdown+superscript+subscript-implicit_figures", "-t", "docx",
                    "--resource-path", str(MS), "-o", str(out)], check=True)
    style_docx(out, line_numbers=False)
    doc = Document(out)
    for name in ("Normal", "Body Text", "First Paragraph", "Compact"):
        if name in [s.name for s in doc.styles]:
            doc.styles[name].paragraph_format.line_spacing = 1.15
            doc.styles[name].paragraph_format.space_after = Pt(5)
    doc.save(out)
    return out


def to_pdf(paths):
    soffice = shutil.which("soffice") or r"C:\Program Files\LibreOffice\program\soffice.exe"
    subprocess.run([soffice, "--headless", "--convert-to", "pdf", "--outdir", str(MS), *map(str, paths)],
                   check=True, capture_output=True, timeout=170)


# --------------------------------------------------------------------------- supplementary tables

TCGA = {
    "ACC": "Adrenocortical carcinoma", "BLCA": "Bladder urothelial carcinoma", "BRCA": "Breast invasive carcinoma",
    "CESC": "Cervical squamous cell carcinoma and endocervical adenocarcinoma", "CHOL": "Cholangiocarcinoma",
    "COAD": "Colon adenocarcinoma", "DLBC": "Diffuse large B-cell lymphoma", "ESCA": "Oesophageal carcinoma",
    "GBM": "Glioblastoma", "HNSC": "Head and neck squamous cell carcinoma", "KICH": "Kidney chromophobe",
    "KIRC": "Kidney renal clear cell carcinoma", "KIRP": "Kidney renal papillary cell carcinoma",
    "LAML": "Acute myeloid leukaemia", "LGG": "Brain lower-grade glioma", "LIHC": "Liver hepatocellular carcinoma",
    "LUAD": "Lung adenocarcinoma", "LUSC": "Lung squamous cell carcinoma", "MESO": "Mesothelioma",
    "OV": "Ovarian serous cystadenocarcinoma", "PAAD": "Pancreatic adenocarcinoma",
    "PCPG": "Phaeochromocytoma and paraganglioma", "PRAD": "Prostate adenocarcinoma", "READ": "Rectum adenocarcinoma",
    "SARC": "Sarcoma", "SKCM": "Skin cutaneous melanoma", "STAD": "Stomach adenocarcinoma",
    "TGCT": "Testicular germ cell tumour", "THCA": "Thyroid carcinoma", "THYM": "Thymoma",
    "UCEC": "Uterine corpus endometrial carcinoma", "UCS": "Uterine carcinosarcoma", "UVM": "Uveal melanoma",
}


def tcga_table():
    g = pd.read_csv(RESULTS / "round04/T1/gate_by_cancer.tsv", sep="\t").query("method == 'ssGSEA'")
    assert len(g) == 33
    status = {"ok": "Fitted", "event_rule": "Fewer than 10 events per coefficient",
              "no_valid_endpoint": "No recommended endpoint"}
    fmt = lambda h, lo, hi: "" if pd.isna(h) else f"{h:.2f} ({lo:.2f}–{hi:.2f})"
    rows = ["### Supplementary Table 4. TCGA cancer types, endpoints and paired Cox models",
            "",
            "Hazard ratios are per standard deviation of score, adjusted for age and stage (age only where fewer than two stage levels were available). Values are from the primary ssGSEA scores.",
            "",
            "| Code | Cancer type | Endpoint | Patients | Events | Model | Full HR (95% CI) | Remaining HR (95% CI) |",
            "| --- | --- | --- | ---: | ---: | --- | --- | --- |"]
    for r in g.sort_values("cancer").itertuples():
        endpoint = "" if r.endpoint == "none" else r.endpoint
        n = "" if r.endpoint == "none" else f"{int(r.n):,}"
        e = "" if r.endpoint == "none" else f"{int(r.events)}"
        rows.append(f"| {r.cancer} | {TCGA[r.cancer]} | {endpoint} | {n} | {e} | {status[r.full_status]} | "
                    f"{fmt(r.full_HR, r.full_lo, r.full_hi)} | {fmt(r.rest_HR, r.rest_lo, r.rest_hi)} |")
    return "\n".join(rows)


# --------------------------------------------------------------------------- source data workbook

def source_data_package():
    folders = sorted([p for p in (MS / "Source_Data").iterdir() if p.is_dir()],
                     key=lambda p: (p.name.startswith("Supp"), int(re.findall(r"\d+", p.name)[0])))
    index = []
    with pd.ExcelWriter(MS / "Source_Data.xlsx", engine="openpyxl") as xl:
        readme = []
        for folder in folders:
            short = ("SFig" if folder.name.startswith("Supp") else "Fig") + re.findall(r"\d+", folder.name)[0]
            tab = pd.read_csv(folder / "table_index.tsv", sep="\t")
            for row in tab.itertuples():
                sheet = f"{short}_{row.table[:-4]}"[:31]
                assert sheet not in [i["sheet"] for i in index]
                pd.read_csv(folder / row.table, sep="\t", low_memory=False).to_excel(xl, sheet_name=sheet, index=False)
                index.append({"sheet": sheet, "figure": folder.name.replace("_", " "), "file": f"{folder.name}/{row.table}",
                              "rows": row.rows, "project_source": row.source})
        pd.DataFrame(index).to_excel(xl, sheet_name="Index", index=False)
    book = __import__("openpyxl").load_workbook(MS / "Source_Data.xlsx")
    book.move_sheet("Index", offset=-(len(book.sheetnames) - 1))
    book.save(MS / "Source_Data.xlsx")
    return index


SOURCE_README = """# Source Data

`Source_Data.xlsx` contains one worksheet per table plotted in Figs. 1–7 and Supplementary Fig. 1; the `Index` worksheet lists every sheet, its figure, row count and the frozen project output it was exported from. The same tables are provided as tab-separated UTF-8 files in the `Figure_N` and `Supplementary_Figure_1` folders, each with a `table_index.tsv`. Lowercase letters at the start of a file name give the panel or panels. Empty numeric fields are unavailable or ineligible estimates.

- Figure 1: published membership of the four Th2 lists, the 8/18 gene partition, and correlations with the E2F score in 33 TCGA cancer types and 23 DepMap lineages (the DepMap table also lists the lineages with fewer than five models, which are not plotted).
- Figure 2: patient-level source fractions (0–1 scale; 0–100 in the figure) and cohort medians, the T-cell-only attribution in the four original cohorts, equal-cell per-cell expression in seven ccRCC tumours, cohort-level and pooled tracking correlations, and the matched breast bulk and pseudobulk correlations.
- Figure 3: drug-minus-vehicle score differences (score units; ×10³ in the figure) with standardized effects and the prespecified U3 ratios, isogenic RB1 effects with interaction P values, and NeoPalAna paired changes and summaries.
- Figure 4: Kaplan–Meier steps with numbers at risk (time in days), log-rank results, continuous Cox estimates, random-deletion and matched-set comparisons, and the hazard ratios for the independent cohorts.
- Figure 5: paired full-minus-remaining log hazard ratio differences with bootstrap intervals and random-deletion ranges for 22 cancer types, the nine cancer types with adverse full-score associations, and the pooled-estimate sensitivity analyses.
- Figure 6: gene-level correlations for the example cancer type, cancer-level profile similarity and the membership of the 100 strongest positive correlates for every cancer type and score.
- Figure 7: source and tracking coordinates for all 364 signatures, with a flag for the 340 evaluable entries plotted. An xCell entry represents one constituent list.
- Supplementary Figure 1: published Şenbabaoğlu et al. Th2 scores and missense counts, historical score agreement, and disease-specific survival models.
"""


# --------------------------------------------------------------------------- main

def apply_public_metadata(body_md):
    out = body_md.replace("\n\n### Reporting summary", LLM_DISCLOSURE + "\n\n### Reporting summary", 1)
    assert "### Use of large language models" in out
    out = re.sub(
        r"(?s)(## Code availability\n\n)(.+?)(\Z)",
        lambda m: m.group(1) + CODE_AVAIL_PUBLIC,
        out,
    )
    assert GITHUB_URL in out
    return out


def main(make_pdf=True):
    title, body, legends = split_manuscript((WORK / "S09_Manuscript_source.md").read_text(encoding="utf-8"))
    order = {}
    body_n = number(body, order)
    blocks = figure_blocks(number(legends, order))
    refs = "## References\n\n" + reference_list(order)
    figs = figures_md(blocks)
    head = f"# {title}\n\n"
    body_public = apply_public_metadata(body_n)
    manuscript = export(
        NAMES["manuscript"],
        head + AUTHOR_BLOCK + "\n\n" + body_public + "\n\n" + refs + "\n\n" + END_NOTES + "\n\n" + figs,
    )
    blinded = export(NAMES["blinded"], head + body_n + "\n\n" + figs + "\n\n" + refs)

    supp_src = (WORK / "S09_Supplementary_source.md").read_text(encoding="utf-8")
    supp_src = supp_src.replace("<!-- TCGA_TABLE -->", tcga_table())
    s_order = {}
    supp = number(supp_src, s_order)
    supplement = export(NAMES["supplement"], supp + "\n\n## Supplementary References\n\n" + reference_list(s_order),
                        line_numbers=False)

    cover = export_editorial("S09_Cover_Letter")
    reporting = export_editorial("S09_Reporting_Summary")

    index = source_data_package()
    (MS / "Source_Data" / "README.md").write_text(SOURCE_README, encoding="utf-8")

    sections = {}
    for part in re.split(r"(?m)^## ", body)[1:]:
        name, text = part.split("\n", 1)
        sections[name.strip()] = text
    main_words = sum(word_count(sections[s]) for s in ("Introduction", "Results", "Discussion"))
    counts = {
        "title_words": len(title.split()),
        "abstract_words": word_count(sections["Abstract"]),
        "main_text_words_intro_results_discussion": main_words,
        "methods_words": word_count(sections["Methods"]),
        "legend_words": {f"Fig. {n}": word_count(text) for n, _, text in blocks},
        "display_items": len(blocks),
        "main_references": len(order),
        "supplementary_references": len(s_order),
        "source_data_sheets": len(index),
    }
    (WORK / "word_counts.json").write_text(json.dumps(counts, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(counts, indent=2, ensure_ascii=False))
    if make_pdf:
        to_pdf([manuscript, blinded, supplement, cover, reporting])
        print("PDF written")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-pdf", action="store_true")
    main(not ap.parse_args().no_pdf)
