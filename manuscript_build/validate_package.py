import csv
import hashlib
import json
import re
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import openpyxl
import pymupdf
from docx import Document
from PIL import Image


WORK = Path(__file__).resolve().parent
ROOT = WORK.parents[1]
MANUSCRIPT = ROOT / 'Manuscript'
FINAL = ('S09_Manuscript_v0.1', 'S09_Blinded_v0.1', 'S09_Supplementary_Information_v0.1')


def load_tsv(path):
    with (ROOT / path).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


base = 'Results/round06/P1/all10/'
target = {
    row['signature']: float(row['rho'])
    for row in load_tsv(base + 'grades.tsv')
    if row['scenario'] == 'native' and row['grade'] in ('A', 'B', 'C')
}
malignant_e2f = {
    row['signature']: float(row['rho'])
    for row in load_tsv(base + 'pooled_tracking.tsv')
    if row['scenario'] == 'native' and row['reference'] == 'malignant_E2F'
    and row['signature'] in target
}
assert set(target) == set(malignant_e2f) and len(target) == 340
target_count = sum(correlation >= 0.5 for correlation in target.values())
assert target_count == 266
e2f_threshold = {gene_set: rho for gene_set, rho in malignant_e2f.items() if rho >= 0.3}
assert set(e2f_threshold) == {
    'Bindea_S1|Th2 cells', 'PanImmune|Th2 cells', 'xCell|pro B-cells%NOVERSHTERN%1.txt',
}

main_words = json.loads((WORK / 'word_counts.json').read_text(encoding='utf-8'))
assert main_words['title_words'] <= 15
assert main_words['abstract_words'] <= 150
assert main_words['main_text_words_intro_results_discussion'] <= 5000
assert main_words['display_items'] == 7
assert all(w <= 350 for w in main_words['legend_words'].values())

doc_checks = {}
for stem in FINAL:
    doc = Document(MANUSCRIPT / (stem + '.docx'))
    lines = [p.text for p in doc.paragraphs]
    with ZipFile(MANUSCRIPT / (stem + '.docx')) as archive:
        for name in archive.namelist():
            if name == 'word/comments.xml':
                comments = ElementTree.fromstring(archive.read(name))
                assert not comments.findall('.//{*}comment')
    assert doc.core_properties.author == doc.core_properties.last_modified_by == ''
    assert not re.search(r'\[@|\b(?:TBD|TODO|TK|XXXX)\b|<!--', '\n'.join(lines), re.I)
    if 'Supplementary' in stem:
        assert len(doc.tables) == 4
        assert '0.0008' in '\n'.join(lines) and '0.0089' in '\n'.join(lines)
    else:
        assert sum(bool(re.match(r'^Figure [1-7] \|', line)) for line in lines) == 7
        if 'Blinded' in stem:
            assert lines.index('Figure legends') < lines.index('References')
            assert not re.search(r'Minhao|Texas Tech|minhliu|chineseschrodingercat|OpenAI|Codex|\bClaude\b|\bGemini\b|OneDrive', '\n'.join(lines), re.I)
        else:
            joined = '\n'.join(lines)
            assert 'Minhao Liu' in joined and 'minhliu@ttu.edu' in joined and 'Texas Tech University' in joined
            assert 'https://github.com/chineseschrodingercat/th2-proliferation-audit' in joined
            assert 'no competing interests' in joined.lower()
            assert (lines.index('Discussion') < lines.index('Methods') < lines.index('Data availability')
                    < lines.index('Code availability') < lines.index('References')
                    < lines.index('Acknowledgements') < lines.index('Author contributions')
                    < lines.index('Competing interests') < lines.index('Funding') < lines.index('Figure legends'))

    images = 0
    figures_in_pdf = set()
    with pymupdf.open(MANUSCRIPT / (stem + '.pdf')) as pdf:
        for page in pdf:
            page_images = page.get_image_info()
            images += len(page_images)
            content = page.get_text()
            assert len(content.strip()) > 100, (stem, page.number + 1)
            assert '\ufffd' not in content
            # Verify no duplicate page numbers in footer
            footer_blocks = [b for b in page.get_text('blocks') if b[1] > 700 and b[4].strip() == str(page.number + 1)]
            assert len(footer_blocks) == 1, (stem, page.number + 1, footer_blocks)
            if page_images:
                if 'Supplementary' in stem:
                    assert len(page_images) == 1 and 'Supplementary Fig. 1' in content
                else:
                    figure_numbers = re.findall(r'Figure ([1-7]) \|', content)
                    assert len(page_images) == len(figure_numbers) == 1, (stem, page.number + 1, figure_numbers)
                    figures_in_pdf.update(figure_numbers)
        expected_imgs = 1 if 'Supplementary' in stem else 7
        assert images == expected_imgs, (stem, images)
        if 'Supplementary' not in stem:
            assert figures_in_pdf == set('1234567')
        assert not pdf.metadata.get('author')
        doc_checks[stem] = {'pages': len(pdf), 'figures': images}

figure_checks = {}
main_docx = MANUSCRIPT / 'S09_Manuscript_v0.1.docx'
with ZipFile(main_docx) as archive:
    main_media = {
        hashlib.sha256(archive.read(path)).hexdigest()
        for path in archive.namelist() if path.startswith('word/media/')
    }
supp_docx = MANUSCRIPT / 'S09_Supplementary_Information_v0.1.docx'
with ZipFile(supp_docx) as archive:
    supp_media = {
        hashlib.sha256(archive.read(path)).hexdigest()
        for path in archive.namelist() if path.startswith('word/media/')
    }

for stem, key, media in [*( (f'Figure_{n}', f'Figure_{n}', main_media) for n in range(1, 8) ),
                         ('Supplementary_Figure_1', 'Supplementary_Figure_1', supp_media)]:
    path = MANUSCRIPT / 'Figures' / f'{stem}.png'
    with Image.open(path) as png:
        assert all(abs(dpi - 600) < 1 for dpi in png.info['dpi'])
        dims = png.size
    svg = path.with_suffix('.svg').read_text(encoding='utf-8')
    assert '<svg' in svg and '<text' in svg
    assert hashlib.sha256(path.read_bytes()).hexdigest() in media
    tsv = list((MANUSCRIPT / 'Source_Data' / key).glob('*.tsv'))
    assert len(tsv) >= 2 and all(table.stat().st_size for table in tsv)
    figure_checks[key] = {'png_px': list(dims), 'source_tables': len(tsv)}

wb = openpyxl.load_workbook(MANUSCRIPT / 'Source_Data.xlsx', read_only=True)
assert wb.sheetnames[0] == 'Index' and len(wb.sheetnames) == main_words['source_data_sheets'] + 1
wb.close()

with ZipFile(MANUSCRIPT / 'Supplementary_Data_1.zip') as archive:
    assert archive.testzip() is None and len(archive.namelist()) == 15

with ZipFile(MANUSCRIPT / 'Supplementary_Software_1.zip') as archive:
    assert archive.testzip() is None and len(archive.namelist()) >= 100

receipt = {
    'markdown_word_counts': main_words,
    'rendered_docs': doc_checks,
    'rendered_figures': figure_checks,
    'target_lineage_tracking': {'eligible': len(target), 'rho_ge_0.5': target_count},
    'malignant_e2f_tracking': {'eligible': len(malignant_e2f), 'rho_ge_0.3': e2f_threshold},
}
(WORK / 'final_verification.json').write_text(json.dumps(receipt, indent=2), encoding='utf-8')
print(json.dumps(receipt, indent=2))
