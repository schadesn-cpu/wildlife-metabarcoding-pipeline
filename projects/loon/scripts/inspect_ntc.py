import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

def inspect(name, tsv, prefixes, blast):
    hdr=open(tsv).read().splitlines()[1].split('\t')
    ctrl={h:i for i,h in enumerate(hdr) if h.upper() in ('NTC','PAC','XB')}
    scols=[(h,i) for i,h in enumerate(hdr) if norm(h)]
    best={}
    for l in open(blast):
        f=l.rstrip('\n').split('\t')
        if len(f)<7: continue
        q=f[0]
        try: b=float(f[5])
        except: continue
        if q not in best or b>best[q][0]: best[q]=(b,f[-1])
    print('=== '+name+' ===')
    found=False
    for i,l in enumerate(open(tsv)):
        if i<2: continue
        f=l.rstrip('\n').split('\t')
        if any(f[0].startswith(p) for p in prefixes):
            found=True
            ntc=float(f[ctrl['NTC']]) if 'NTC' in ctrl else 0
            xb=float(f[ctrl['XB']]) if 'XB' in ctrl else 0
            pac=float(f[ctrl['PAC']]) if 'PAC' in ctrl else 0
            sr=[(norm(h),float(f[idx])) for h,idx in scols if float(f[idx])>0]
            st=sum(r for _,r in sr)
            tax=best.get(f[0],(0,'?'))[1][:45]
            print('  ASV '+f[0][:14]+'  ['+tax+']')
            print('    NTC='+str(int(ntc))+'  XB='+str(int(xb))+'  PAC='+str(int(pac)))
            print('    real samples: '+str(int(st))+' reads in '+str(len(sr))+' birds')
            print('    ratio samples:NTC = '+str(round(st/max(ntc,1),1))+'x')
            print('    top birds: '+str(sorted(sr,key=lambda x:-x[1])[:4]))
    if not found:
        print('  (no ASV matched prefix -- check the ID)')

inspect('MiFish','/tmp/base/ft.tsv',['643b5b60'],'analysis_DvT_2026-07-08/blast/blast_mifish.tsv')
inspect('cytB','/tmp/cytb_hc/ft.tsv',['99d0c236'],'analysis_DvT_2026-07-08/blast/blast_cytb.tsv')
