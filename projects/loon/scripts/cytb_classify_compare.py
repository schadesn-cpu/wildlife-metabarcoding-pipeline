import re

# --- load reads from host-clean cytB ---
reads={}
for i,l in enumerate(open('/tmp/cytb_hc/ft.tsv')):
    if i<2: continue
    f=l.rstrip('\n').split('\t'); reads[f[0]]=sum(float(x) for x in f[1:])
tot=sum(reads.values())

# --- merge BOTH blast files (original + no-hit rerun) ---
best={}
for fn in ['analysis_DvT_2026-07-08/blast/blast_cytb.tsv',
           'analysis_DvT_2026-07-08/blast/blast_cytb_nohit.tsv']:
    for l in open(fn):
        f=l.rstrip('\n').split('\t')
        if len(f)<7: continue
        q=f[0]
        try: b=float(f[5])
        except: continue
        if q not in best or b>best[q][0]: best[q]=(b,f[-1])

# --- classification vocabularies ---
LOCAL_FISH = ['perca','alosa','brevoortia','ammodytes','micropterus','lepomis','salvelinus',
 'morone','notemigonus','fundulus','urophycis','merluccius','esox','osmerus','catostomus',
 'ictalurus','sander','centropristis','prionotus','menidia','paralichthys','etropus','pholis',
 'myoxocephalus','gasterosteus','trachurus','leiostomus','rhinichthys','semotilus','ameiurus',
 'pseudopleuronectes','tautoga','anchoa','clupea harengus','pomatomus','cyprinus','carassius',
 'gobio','notropis','luxilus','cottus','petromyzon','anguilla rostrata','microgadus','tautogolabrus']
# broad fish signal (any ray-finned / cartilaginous fish, incl non-local congeners)
BROAD_FISH = LOCAL_FISH + ['sardina','sprattus','epinephelus','stegostoma','lagocephalus',
 'leuciscus','engraulis','scomber','thunnus','gadus','pollachius','sebastes','lampris',
 'actinopteri','teleost','clupe','cyprin','pleuronect','gobiidae','labridae','sparidae',
 'serranidae','carangidae','scombridae','pufferfish','shark','ray-finned','osteichthy',
 'chondrichthy','elasmobranch']
INVERT = ['faxonius','cambarus','orconectes','crayfish','crangon','cancer','carcinus',
 'palaemon','crustacea','malacostraca','amphipod','gammarus','decapoda','isopod','mysid']
AMPH = ['necturus','ambystoma','lithobates','rana ','amphiuma','siren ']  # aquatic amphibians only
NONPREY = ['bacteri','virus','sars','phage','homo sapiens','falco','accipiter','calonectris',
 'gavia','pseudois','ovis','bos ','sus scrofa','canis','felis','mus musculus','rattus',
 'hydrophis','naja','plethodon','desmognathus','plant','fungi','archaea']

def classify(t, mode):
    tl=t.lower()
    if any(k in tl for k in NONPREY): return 'nonprey'
    if mode=='local':
        if any(k in tl for k in LOCAL_FISH): return 'fish'
        if any(k in tl for k in INVERT): return 'invert'
        if any(k in tl for k in AMPH): return 'amph'
        return 'excluded'
    if mode=='broad':
        if any(k in tl for k in BROAD_FISH): return 'fish'
        if any(k in tl for k in INVERT): return 'invert'
        if any(k in tl for k in AMPH): return 'amph'
        return 'excluded'
    if mode=='negative':  # keep everything not clearly nonprey
        if any(k in tl for k in INVERT): return 'invert'
        if any(k in tl for k in AMPH): return 'amph'
        return 'fish'  # assume remaining vertebrate hits are fish/candidate prey

for mode in ['local','broad','negative']:
    c={}; cr={}
    nohit_reads=0; nohit_asv=0
    for asv,r in reads.items():
        if asv not in best:
            nohit_reads+=r; nohit_asv+=1; continue
        cl=classify(best[asv][1], mode)
        c[cl]=c.get(cl,0)+1; cr[cl]=cr.get(cl,0)+r
    prey_asv=c.get('fish',0)+c.get('invert',0)+c.get('amph',0)
    prey_reads=cr.get('fish',0)+cr.get('invert',0)+cr.get('amph',0)
    print(f'=== MODE: {mode} ===')
    print(f'  PREY: {prey_asv} ASVs, {int(prey_reads):,} reads ({100*prey_reads/tot:.1f}%)')
    print(f'    fish={c.get("fish",0)} invert={c.get("invert",0)} amph={c.get("amph",0)}')
    print(f'  nonprey(explicit): {c.get("nonprey",0)} ASVs, {int(cr.get("nonprey",0)):,} reads')
    print(f'  excluded(unmatched): {c.get("excluded",0)} ASVs, {int(cr.get("excluded",0)):,} reads')
    print(f'  no-BLAST-hit (artifacts): {nohit_asv} ASVs, {int(nohit_reads):,} reads')
    print()
