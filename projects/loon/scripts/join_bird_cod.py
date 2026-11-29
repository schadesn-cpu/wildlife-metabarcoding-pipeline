import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# 1. COD per bird
raw=open('metadata/COD_evidence_streams.tsv').read().splitlines()
start=next(i for i,l in enumerate(raw) if l.split('\t')[0]=='TV')
hdr=raw[start].split('\t')
cod={}
for l in raw[start+1:]:
    f=l.split('\t')
    tv=norm(f[0])
    if tv: cod[tv]=dict(zip(hdr,f))

# 2. parasite detections per bird (v2 confirmation table)
det={}
for l in open('analysis_DvT_2026-07-08/blast/diagnosis_confirmation_table_v2.tsv').read().splitlines()[1:]:
    f=l.split('\t')
    if len(f)<7: continue
    tv=norm(f[0])
    if not tv: continue
    if 'subclinical' in f[6] or 'confirmed' in f[6]:
        det.setdefault(tv,[]).append(f[2]+' '+f[3]+'%')

# figure out which columns exist
print("COLUMNS available:", hdr)
print("="*90)

# 3. join
header = "BIRD".ljust(10)+"DvT".ljust(9)+"MOLECULAR PARASITES".ljust(45)+"| DEATH"
print(header)
print("-"*90)
for tv in sorted(cod):
    dvt=cod[tv].get('DvT','?')
    para='; '.join(det.get(tv,[])) or '-'
    # try several likely death-detail columns
    death=''
    for k in ['PI_Listed','COD_detail','COD','Diagnosis','cause','COD_broad']:
        if cod[tv].get(k,'').strip():
            death=cod[tv][k]; break
    line = tv.ljust(10)+str(dvt).ljust(9)+para[:43].ljust(45)+"| "+death[:40]
    print(line)
