#!/usr/bin/env python3
"""Parasite detection by Disease vs Trauma, with appropriate stats:
 - Fisher's exact per parasite (binary detected/not x 2 groups)
 - Mann-Whitney U on per-bird parasite RICHNESS (count of parasite types, 0-6)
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
dvt={}
for l in open(mf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: dvt[tv]=c[ci['Disease_vs_Trauma']]
D=[tv for tv in allb if dvt.get(tv)=='Disease']; T=[tv for tv in allb if dvt.get(tv)=='Trauma']

try:
    from scipy.stats import fisher_exact, mannwhitneyu
    have=True
except: have=False

print(f'18S birds {len(allb)} | Disease {len(D)} | Trauma {len(T)}\n')
print(f"{'Parasite':16}{'Disease':>13}{'Trauma':>13}{'Fisher p':>11}")
print('-'*53)
for g in GROUPS:
    dd=sum(1 for tv in D if pa[g].get(tv)); tt=sum(1 for tv in T if pa[g].get(tv))
    line=f'{g:16}{dd:>4}/{len(D)} ({100*dd/len(D):3.0f}%){tt:>5}/{len(T)} ({100*tt/len(T):3.0f}%)'
    if have:
        # 2x2: [[det_D, notdet_D],[det_T, notdet_T]]
        _,p=fisher_exact([[dd,len(D)-dd],[tt,len(T)-tt]])
        line+=f'{p:>11.3f}'
    print(line)

# per-bird richness (count of parasite types detected)
rich={tv:sum(1 for g in GROUPS if pa[g].get(tv)) for tv in allb}
rD=[rich[tv] for tv in D]; rT=[rich[tv] for tv in T]
import statistics as st
print(f'\nPer-bird parasite RICHNESS (0-6 types):')
print(f'  Disease: median {st.median(rD):.1f}, mean {st.mean(rD):.2f}')
print(f'  Trauma:  median {st.median(rT):.1f}, mean {st.mean(rT):.2f}')
if have:
    u,p=mannwhitneyu(rD,rT,alternative='two-sided')
    print(f'  Mann-Whitney U p = {p:.3f}  (2-group = KW equivalent)')
anyD=sum(1 for tv in D if rich[tv]>0); anyT=sum(1 for tv in T if rich[tv]>0)
print(f'\nANY parasite: Disease {anyD}/{len(D)} ({100*anyD/len(D):.0f}%) | Trauma {anyT}/{len(T)} ({100*anyT/len(T):.0f}%)')
