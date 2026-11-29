import re, subprocess, collections
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# ---- prey classifier (fish + inverts), on a taxonomy/title string ----
FISH=['actinopteri','teleostei','clupe','alosa','perca','micropterus','salvelinus',
      'gasterosteus','ammodytes','brevoortia','urophycis','morone','lepomis','notemigonus',
      'cottus','myoxocephalus','pholis','merluccius','paralichthys','menidia','leiostomus',
      'prionotus','trachurus','cyprin','osmerus','esox','catostomus','rhinichthys','semotilus',
      'ameiurus','pseudopleuronectes','centropristis','tautoga','fundulus','anchoa','pleuronect',
      'salmon','trout','herring','minnow','sculpin','flounder','hake','bass','perch','shiner']
INVERT=['faxonius','crayfish','cambarid','pacifastacus','crangon','cancer','crab','shrimp',
        'amphipod','byblis','neohela','caulleriella','daphnia','crustacea','malacostraca',
        'decapoda','copepoda','gammar','mysid','isopod']
NONPREY=['gavia','aves','bacteria','cestoda','trematoda','nematoda','eimeria','plasmodium',
         'schistocephalus','parorchites','apicomplexa','digenea','hymenolepis','fungi','uncultured']

def classify(t):
    tl=str(t).lower()
    for k in NONPREY:
        if k in tl: return None  # not prey
    for k in FISH:
        if k in tl: return ('fish', tl)
    for k in INVERT:
        if k in tl: return ('invert', tl)
    return None

# ---- get a per-ASV label for a marker: prefer BLAST stitle, fallback taxonomy ----
def load_blast_labels(blastfile):
    best={}
    try:
        for l in open(blastfile):
            f=l.rstrip('\n').split('\t')
            if len(f)<7: continue
            q=f[0]
            try: b=float(f[5])
            except: continue
            if q not in best or b>best[q][0]: best[q]=(b,f[-1])
    except FileNotFoundError:
        pass
    return {q:t for q,(b,t) in best.items()}

# ---- read a clean table, return {asv: {bird: reads}} ----
def load_table(tsv):
    hdr=open(tsv).read().splitlines()[1].split('\t')
    d={}
    for i,line in enumerate(open(tsv)):
        if i<2: continue
        f=line.rstrip('\n').split('\t')
        d[f[0]]={norm(h):float(v) for h,v in zip(hdr[1:],f[1:]) if norm(h) and float(v)>0}
    return d

# export clean tables
for name,qza in [('MiFish','qiime2/MiFish/all/dada2/table_MiFish_HOSTCLEAN_2026-07-09.qza'),
                 ('cytb','qiime2/cytb/all/dada2/table_cytB_HOSTCLEAN_2026-07-09.qza')]:
    subprocess.run(['qiime','tools','export','--input-path',qza,'--output-path',f'/tmp/{name}_c'],capture_output=True)
    subprocess.run(['biom','convert','-i',f'/tmp/{name}_c/feature-table.biom','-o',f'/tmp/{name}_c/ft.tsv','--to-tsv'],capture_output=True)

markers={
 'MiFish':('/tmp/MiFish_c/ft.tsv','analysis_DvT_2026-07-08/blast/blast_mifish.tsv'),
 'cytb':('/tmp/cytb_c/ft.tsv','analysis_DvT_2026-07-08/blast/blast_cytb.tsv'),
}

# build prey detections: {(taxon_label): {bird: max_reads_any_asv}} at ASV level, then threshold
# We'll produce, for each threshold, #detections and #distinct prey taxa
for thresh in [1,10,50]:
    prey_taxa=set()
    detections=0  # bird x taxon cells
    cells=collections.defaultdict(set)  # taxon -> set of birds
    for mk,(tsv,blast) in markers.items():
        labels=load_blast_labels(blast)
        tab=load_table(tsv)
        for asv,birds in tab.items():
            lab=labels.get(asv,'')
            cl=classify(lab)
            if not cl: continue
            # taxon name = first 2 words of the stitle (genus species)
            taxon=' '.join(str(lab).split()[:2])
            for b,r in birds.items():
                if r>=thresh:
                    cells[taxon].add(b); prey_taxa.add(taxon)
    total_cells=sum(len(v) for v in cells.values())
    print(f'threshold >={thresh:>3} reads:  {len(prey_taxa):>3} prey taxa,  {total_cells:>4} bird-taxon detections')

# also dump the taxon list at >=10 for inspection
print()
print('=== prey taxa at >=10 reads (candidate figure rows) ===')
labels_all={}
cells=collections.defaultdict(set)
for mk,(tsv,blast) in markers.items():
    labels=load_blast_labels(blast); tab=load_table(tsv)
    for asv,birds in tab.items():
        cl=classify(labels.get(asv,''))
        if not cl: continue
        taxon=' '.join(str(labels.get(asv,'')).split()[:2])
        kind=cl[0]
        for b,r in birds.items():
            if r>=10: cells[(kind,taxon)].add(b)
for (kind,taxon),birds in sorted(cells.items(),key=lambda x:(x[0][0],-len(x[1]))):
    print(f'  [{kind:6}] {taxon:35} {len(birds)} birds')
