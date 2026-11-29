import re
# reads
reads={}
for i,l in enumerate(open('/tmp/cytb_hc/ft.tsv')):
    if i<2: continue
    f=l.rstrip('\n').split('\t'); reads[f[0]]=sum(float(x) for x in f[1:])
# merged BLAST (original + no-hit rerun)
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

LOCAL_FISH = ['perca','alosa','brevoortia','ammodytes','micropterus','lepomis','salvelinus',
 'morone','notemigonus','fundulus','urophycis','merluccius','esox','osmerus','catostomus',
 'ictalurus','sander','centropristis','prionotus','menidia','paralichthys','etropus','pholis',
 'myoxocephalus','gasterosteus','trachurus','leiostomus','rhinichthys','semotilus','ameiurus',
 'pseudopleuronectes','tautoga','anchoa','clupea harengus','pomatomus','cyprinus','carassius',
 'gobio','notropis','luxilus','cottus','petromyzon','anguilla rostrata','microgadus','tautogolabrus']
BROAD_FISH = LOCAL_FISH + ['sardina','sprattus','epinephelus','stegostoma','lagocephalus',
 'leuciscus','engraulis','scomber','thunnus','gadus','pollachius','sebastes','lampris',
 'actinopteri','teleost','clupe','cyprin','pleuronect','gobiidae','labridae','sparidae',
 'serranidae','carangidae','scombridae','pufferfish','shark','ray-finned','osteichthy',
 'chondrichthy','elasmobranch']
INVERT = ['faxonius','cambarus','orconectes','crayfish','crangon','cancer','carcinus',
 'palaemon','crustacea','malacostraca','amphipod','gammarus','decapoda','isopod','mysid']
AMPH = ['necturus','ambystoma','lithobates','rana ','amphiuma','siren ']
NONPREY = ['bacteri','virus','sars','phage','homo sapiens','falco','accipiter','calonectris',
 'gavia','pseudois','ovis','bos ','sus scrofa','canis','felis','mus musculus','rattus',
 'hydrophis','naja','plethodon','desmognathus','plant','fungi','archaea']

def is_prey(t):
    tl=t.lower()
    if any(k in tl for k in NONPREY): return False
    if any(k in tl for k in BROAD_FISH): return True
    if any(k in tl for k in INVERT): return True
    if any(k in tl for k in AMPH): return True
    return False

prey=[asv for asv in reads if asv in best and is_prey(best[asv][1])]
open('/tmp/cytb_prey_keep.tsv','w').write('feature-id\n'+'\n'.join(prey))
pr=sum(reads[a] for a in prey)
print(f'cytB PREY ASVs (broad): {len(prey)}')
print(f'cytB PREY reads: {int(pr):,} ({100*pr/sum(reads.values()):.1f}%)')
