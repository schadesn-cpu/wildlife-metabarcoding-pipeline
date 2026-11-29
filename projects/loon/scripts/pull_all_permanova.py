#!/usr/bin/env python3
"""Extract PERMANOVA/PERMDISP pseudo-F, p, sample size from all relevant .qzv files.
Reads the exported index.html tables. Run in project root."""
import subprocess, re, os, glob, tempfile

def extract(qzv):
    if not os.path.exists(qzv): return None
    d=tempfile.mkdtemp()
    subprocess.run(['qiime','tools','export','--input-path',qzv,'--output-path',d],
                   capture_output=True)
    html=os.path.join(d,'index.html')
    if not os.path.exists(html): return None
    txt=open(html).read()
    # strip tags, pull numeric cells in order
    flat=re.sub(r'<[^>]*>',' ',txt)
    # find sample size, pseudo-F, p-value by proximity to labels
    def near(label):
        m=re.search(label+r'\s*([0-9]+\.?[0-9]*)', flat, re.I)
        return m.group(1) if m else '?'
    n=near('sample size')
    F=near('pseudo-F')
    p=near('p-value')
    return dict(n=n,F=F,p=p)

targets={
 'SEASON all (BC)':      'results_current_2026-07-13/16S/all/diversity/bray_curtis_permanova_EcoSeason.qzv',
 'SEASON adults BrvSw (BC)':'results_current_2026-07-13_ADULTS_BrvSw/16S/all/diversity/bray_curtis_permanova_EcoSeason.qzv',
 'DvT (BC)':             'results_current_2026-07-13_DvT/16S/all/diversity/bray_curtis_permanova_Group.qzv',
 'AGE (BC)':             'results_current_2026-07-13_AGE/16S/all/diversity/bray_curtis_permanova_AgeBinary.qzv',
 'SEX (BC)':             'results_current_2026-07-13_SEX/16S/all/diversity/bray_curtis_permanova_Sex.qzv',
 'COD adults (BC)':      'results_current_2026-07-13_ADULTS_COD/16S/all/diversity/bray_curtis_permanova_COD_final.qzv',
 'PERMDISP season all (BC)':'results_current_2026-07-13/16S/all/diversity/bray_curtis_permdisp_EcoSeason.qzv',
 'PERMDISP adults BrvSw (BC)':'results_current_2026-07-13_ADULTS_BrvSw/16S/all/diversity/bray_curtis_permdisp_EcoSeason.qzv',
}
print(f"{'Comparison':30}{'n':>5}{'pseudo-F':>11}{'p':>9}")
print('-'*56)
for name,path in targets.items():
    r=extract(path)
    if r: print(f"{name:30}{r['n']:>5}{r['F']:>11}{r['p']:>9}")
    else: print(f"{name:30}  [file not found: {path.split('/')[0]}...]")

# also hunt for the additive model result (R script output or a text file)
print("\n=== additive model (season + cadaver) — searching ===")
for pat in ['*additive*','*ecoseason_additive*','*season*cadaver*']:
    for f in glob.glob(f'**/{pat}',recursive=True):
        if '_ARCHIVE' not in f and (f.endswith('.txt') or f.endswith('.tsv') or f.endswith('.csv')):
            print(' ',f)
