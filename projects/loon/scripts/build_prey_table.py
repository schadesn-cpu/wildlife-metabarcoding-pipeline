#!/usr/bin/env python3
"""
build_prey_table.py — positive-selection prey filter for a diet marker.
Keeps ONLY ASVs whose BLAST best-hit is a fish or known invertebrate prey taxon.
This handles host + bacteria + other junk in ONE step (MitoFish mislabels can't
be trusted, so we classify on BLAST stitle). Outputs a keep-list for QIIME filtering.
"""
import argparse, re

# Positive prey signals (fish families/genera + invertebrate prey). BLAST stitle-based.
FISH_GENERA = ['notemigonus','prionotus','centropristis','alosa','urophycis','brevoortia',
 'ammodytes','esox','lepomis','etropus','micropterus','perca','salvelinus','gasterosteus',
 'morone','cottus','myoxocephalus','pholis','merluccius','paralichthys','menidia','leiostomus',
 'trachurus','osmerus','catostomus','rhinichthys','semotilus','ameiurus','pseudopleuronectes',
 'tautoga','fundulus','anchoa','clupea','scomber','gadus','pollachius','sebastes','anguilla',
 'salmo','oncorhynchus','coregonus','notropis','cyprinus','carassius','sander','ictalurus',
 'hippoglossus','pleuronectes','limanda','scophthalmus','engraulis','sardina','sprattus',
 'trisopterus','melanogrammus','ciliata','zoarces','myoxocephalus','taurulus','agonus',
 'syngnathus','gasterosteus','pungitius','platichthys','microstomus','glyptocephalus']
FISH_WORDS = ['teleost','actinopterygii','fish ']  # generic, use cautiously
AMPHIBIAN = ['necturus','ambystoma','lithobates','rana ','anaxyrus','notophthalmus',
 'desmognathus','plethodon','amphiuma','siren ']  # plausible aquatic amphibian prey
INVERT = ['faxonius','cambarus','orconectes','pacifastacus','crangon','cancer ','carcinus',
 'palaemon','crustacea','malacostraca','amphipod','gammarus','byblis','neohela','caprella',
 'mysid','crab','shrimp','crayfish','decapoda','isopod','copepod']

def is_prey(title):
    t = str(title).lower()
    # explicit non-prey guards (belt and suspenders)
    if any(k in t for k in ['bacteri','archaea','gavia','aves','uncultured microorg',
                            'clostridi','enterococc','vagococcus','escherichia','shigella',
                            'plesiomonas','pseudomonas','lactobacill','streptococc']):
        return False
    for k in FISH_GENERA:
        if k in t: return ('fish', k)
    for k in AMPHIBIAN:
        if k in t: return ('amphibian', k)
    for k in INVERT:
        if k in t: return ('invert', k)
    # generic fish words only if nothing bacterial matched
    for k in FISH_WORDS:
        if k in t: return ('fish_generic', k)
    return False

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--table-tsv', required=True, help='exported clean feature-table.tsv')
    ap.add_argument('--blast', required=True, help='blast tsv for this marker')
    ap.add_argument('--out-keep', required=True, help='output keep-list (prey ASV ids)')
    ap.add_argument('--report', action='store_true')
    a = ap.parse_args()

    reads = {}
    for i,l in enumerate(open(a.table_tsv)):
        if i<2: continue
        f=l.rstrip('\n').split('\t'); reads[f[0]]=sum(float(x) for x in f[1:])
    best = {}
    for l in open(a.blast):
        f=l.rstrip('\n').split('\t')
        if len(f)<7: continue
        q=f[0]
        try: b=float(f[5])
        except: continue
        if q not in best or b>best[q][0]: best[q]=(b,f[-1])

    prey=[]; nonprey_reads=0; prey_reads=0; unknown=[]
    tot=sum(reads.values())
    for asv,r in reads.items():
        cl=is_prey(best.get(asv,(0,''))[1])
        if cl:
            prey.append(asv); prey_reads+=r
        else:
            nonprey_reads+=r
            if best.get(asv,(0,''))[1] and r>2000:
                unknown.append((r,best[asv][1][:55]))
    open(a.out_keep,'w').write('feature-id\n'+'\n'.join(prey))
    print(f'PREY ASVs kept: {len(prey)} / {len(reads)}')
    print(f'PREY reads: {int(prey_reads):,} ({100*prey_reads/tot:.1f}% of input)')
    print(f'removed (non-prey): {int(nonprey_reads):,} ({100*nonprey_reads/tot:.1f}%)')
    if a.report and unknown:
        print('\nHigh-read NON-prey removed (check these are really not prey):')
        for r,t in sorted(unknown,reverse=True)[:15]:
            print(f'  {int(r):>7}  {t}')

if __name__=='__main__': main()
