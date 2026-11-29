import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

birds=["TV220031","TV230007","TV230018","TV230045","TV230048","TV230050","TV230054",
"TV230062","TV230063","TV230067","TV230084","TV230115","TV230123","TV230124",
"TV240006","TV240036","TV240037","TV240038","TV240041","TV240042","TV240046",
"TV240048","TV240049","TV240050","TV240056","TV240057","TV240059","TV240062",
"TV240069","TV240083","TV240100","TV240106","TV250048","TV250063","TV250064"]
cocc=[44,0,970,6,224,36,49,0,19,0,0,0,47,0,15,620,0,43,10,308,385,284,63,309,507,106,14,400,610,9,53,0,753,43,0]
trem=[5,1495,3268,301,1823,23817,216,45,15170,0,7,4,9912,8545,8353,0,95,0,7,159,0,625,232,560,2792,72,35420,2760,0,187,0,47,19,4789,9]
acan=[0,0,0,0,0,342,0,0,0,0,0,0,0,14,0,0,0,0,0,0,0,0,0,0,0,0,0,4,0,0,0,0,0,0,0]
chro=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,0,0,0,0,0,0,0,0,0,0,0,0,3,0,0,0,0,0,0,0]
enop=[0,0,0,0,4,0,0,0,0,0,0,8,0,0,6,0,0,0,0,0,0,0,0,0,0,0,0,9,0,9,0,0,0,0,0]
nema=[c+e for c,e in zip(chro,enop)]
cest=[0,476,0,160,114793,327,1047,126,0,71,197936,0,20,14,10059,13389,27,0,0,0,0,1889,1244,0,30,0,3,511,0,323,0,146619,200,0,13]
haem=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,17,0,0,0,0,0,0,0,0,0,69,0,0,0,0,0,0,0,0]

grp={b:"Diseased" for b in ["TV230007","TV230018","TV230084","TV240038","TV240041","TV240042","TV240046","TV240048","TV240049","TV240050","TV240056","TV240059","TV240062","TV240069"]}
for b in ["TV230045","TV230048","TV230050","TV230054","TV230062","TV230067","TV230115","TV230123","TV230124","TV240006","TV240036","TV240037","TV240083","TV240100","TV240106","TV250048"]: grp[b]="Trauma"
for b in ["TV220031","TV230063","TV240057","TV250063","TV250064"]: grp[b]="Marine"

TH=10
rows=[("Coccidia (Eimeriidae)",cocc),("Trematoda (Digenea)",trem),
      ("Haemosporida (Plasmodium)",haem),("Cestoda",cest),
      ("Acanthocephala",acan),("Nematoda (free-living)",nema)]
nec={"Coccidia (Eimeriidae)":{"TV230018","TV240056","TV240069"},
     "Trematoda (Digenea)":{"TV240042"},"Haemosporida (Plasmodium)":{"TV240059"},
     "Acanthocephala":{"TV240069"},"Nematoda (free-living)":{"TV240056","TV240069"},"Cestoda":set()}

cnt={b:i for i,b in enumerate(birds)}
gcol={"Diseased":"#D55E00","Trauma":"#56B4E9","Marine":"#CC79A7"}
order=([b for b in birds if grp[b]=="Diseased"]+[b for b in birds if grp[b]=="Trauma"]
       +[b for b in birds if grp[b]=="Marine"])
FILL="#0072B2"; EMPTY="#EFEFEF"; NECB="#000000"

def plot(annotated):
    nr=len(rows); nc=len(order)
    fig,ax=plt.subplots(figsize=(13.5, 4.7 if annotated else 4.1))
    for ri,(rname,vals) in enumerate(rows):
        y=nr-1-ri
        for ci,b in enumerate(order):
            v=vals[cnt[b]]; det=v>=TH; named=b in nec[rname]
            ax.add_patch(Rectangle((ci,y),1,1,facecolor=FILL if det else EMPTY,
                                   edgecolor="white",lw=0.5,zorder=1))
            if named:
                ax.add_patch(Rectangle((ci+0.06,y+0.06),0.88,0.88,fill=False,
                                       edgecolor=NECB,lw=2.0,zorder=3))
    # group bands
    x0=0
    for g in ["Diseased","Trauma","Marine"]:
        n=sum(1 for b in order if grp[b]==g)
        ax.add_patch(Rectangle((x0,nr+0.15),n,0.5,facecolor=gcol[g],edgecolor="white",zorder=2))
        if annotated:
            ax.text(x0+n/2,nr+0.4,f"{g} (n={n})",ha="center",va="center",
                    fontsize=9,color="white",fontweight="bold")
        ax.axvline(x0,color="#888",lw=1.0,zorder=4)
        x0+=n
    ax.axvline(x0,color="#888",lw=1.0,zorder=4)
    ax.set_xlim(0,nc); ax.set_ylim(0,nr+0.75)
    ax.set_yticks([nr-1-i+0.5 for i in range(nr)]); ax.set_yticklabels([r[0] for r in rows],fontsize=10)
    ax.set_xticks([i+0.5 for i in range(nc)])
    ax.set_xticklabels([b.replace("TV","") for b in order],rotation=90,fontsize=6.5)
    for s in ["top","right","left","bottom"]: ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    leg=[Rectangle((0,0),1,1,facecolor=FILL,edgecolor="white",label=f"18S detected (\u2265{TH} reads)"),
         Rectangle((0,0),1,1,facecolor=EMPTY,edgecolor="white",label="not detected"),
         Rectangle((0,0),1,1,fill=False,edgecolor=NECB,lw=2.0,label="named at necropsy")]
    ax.legend(handles=leg,loc="upper left",bbox_to_anchor=(1.005,1.0),
              frameon=False,fontsize=8.5,handlelength=1.3)
    if annotated:
        ax.set_title("18S GI parasite detection vs. necropsy diagnosis",
                     fontsize=13,loc="left",pad=30,fontweight="bold")
        ax.text(0,nr+1.15,"black outline + fill = molecular confirmation of necropsy; "
                "fill alone = subclinical carriage; outline alone = necropsy-only (tissue helminth, not luminal)",
                fontsize=7.8,color="#555",va="bottom")
    fig.tight_layout()
    stem="18S_parasite_detection_vs_necropsy"+("_annotated" if annotated else "")
    for ext in ("png","svg"):
        fig.savefig(f"out18s/{stem}.{ext}",dpi=300,bbox_inches="tight")
    plt.close(fig); return stem

import os; os.makedirs("out18s",exist_ok=True)
print(plot(True)); print(plot(False))
