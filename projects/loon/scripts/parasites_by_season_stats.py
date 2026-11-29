#!/usr/bin/env python3
"""Parasite detection by EcoSeason (3 groups): 
 - chi-square/Fisher per parasite across 3 seasons
 - Kruskal-Wallis on per-bird parasite richness across 3 seasons (KW is right here: 3 groups)
Same 18S counts + threshold as Fig 5. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

cf='results/18S/all/taxonomy/taxonomy_counts_L6_18S.tsv'
lines=open(cf).read().splitlines(); hdr=lines[0].split('\t')
birdcol={i:norm(h) for i,h in enumerate(hdr) if norm(h)}
GROUPS={'Coccidia':['Eimeriida'],'Trematoda':['Trematoda'],'Haemosporida':['Haemosporida'],
        'Cestoda':['Cestoda'],'Acanthocephala':['Acanthocephala'],'Nematoda':['Nematoda']}
TH=10
det={g:{} for g in GROUPS}
for l in lines[1:]:
    c=l.split('\t'); lin=c[0]
    for g,kws in GROUPS.items():
        if any(k in lin for k in kws):
            for i,tv in birdcol.items():
                try: det[g][tv]=det[g].get(tv,0)+float(c[i])
                except: pass
pa={g:{tv:(det[g].get(tv,0)>=TH) for tv in birdcol.values()} for g in GROUPS}
allb=set(birdcol.values())

mf='metadata/metadata_16S_ageclass_CODfinal.tsv'
h=open(mf).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
seas={}
for l in open(mf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: seas[tv]=c[ci['EcoSeason']]
ORDER=['Breeding','Freshwater_Nonbreeding','Saltwater']
byS={s:[tv for tv in allb if seas.get(tv)==s] for s in ORDER}
try:
    from scipy.stats import kruskal, chi2_contingency
    have=True
except: have=False

print('18S birds by season:', {s:len(byS[s]) for s in ORDER}, '\n')
print(f"{'Parasite':16}" + ''.join(f'{s[:8]:>12}' for s in ORDER) + f"{'chi2 p':>10}")
print('-'*62)
for g in GROUPS:
    cells=[]; row=f'{g:16}'
    for s in ORDER:
        d=sum(1 for tv in byS[s] if pa[g].get(tv)); n=len(byS[s])
        row+=f'{d:>3}/{n} ({100*d/n if n else 0:3.0f}%)'.rjust(12)
        cells.append([d, n-d])
    if have:
        try:
            _,p,_,_=chi2_contingency(list(zip(*cells)))
            row+=f'{p:>10.3f}'
        except: row+=f'{"n/a":>10}'
    print(row)

rich={tv:sum(1 for g in GROUPS if pa[g].get(tv)) for tv in allb}
import statistics as st
print('\nPer-bird parasite RICHNESS by season:')
for s in ORDER:
    r=[rich[tv] for tv in byS[s]]
    print(f'  {s:24} median {st.median(r):.1f}, mean {st.mean(r):.2f}  (n={len(r)})')
if have:
    kw=kruskal(*[[rich[tv] for tv in byS[s]] for s in ORDER])
    print(f'  Kruskal-Wallis across seasons p = {kw.pvalue:.3f}')
