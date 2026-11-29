#!/usr/bin/env python3
"""Inspect what 'Saltwater' EcoSeason actually means per bird, and cross-check the
5 bycatch-Marine birds. Helps decide honest habitat-vs-season framing. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
f='metadata/metadata_16S_ageclass_CODfinal.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
def g(c,col):
    return c[ci[col]] if col in ci and ci[col]<len(c) else ''

print("=== all Saltwater-EcoSeason birds ===")
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if not tv: continue
    if g(c,'EcoSeason')=='Saltwater':
        print("  {}: state={} date={} loc={} COD={} DvT={}".format(
            tv, g(c,'State Found'), g(c,'Date Found'),
            g(c,'Location') or g(c,'Collection_source'),
            g(c,'COD_category'), g(c,'Disease_vs_Trauma')))

print()
print("=== the 5 bycatch-Marine (COD_category=Marine) birds ===")
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if not tv: continue
    if g(c,'COD_category')=='Marine':
        print("  {}: EcoSeason={} state={} date={}".format(
            tv, g(c,'EcoSeason'), g(c,'State Found'), g(c,'Date Found')))
