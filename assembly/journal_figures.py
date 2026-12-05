"""Publication layouts from released numeric values and the original tissue-map pixels."""
from pathlib import Path
from functools import lru_cache

import numpy as np
import pandas as pd
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import gaussian_kde, t
from style import PAGE_WIDTH, PANEL_SIZE, configure_type

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "source_data"
OUT = ROOT / "figures/main"
MOB = "mob/"
MODULES = ["Oligodendrocyte_myelin","Olfactory_sensory_input","Mitral_tufted_neuron",
           "GABAergic_interneuron","Endothelial_vascular","Astrocyte_glia"]
NAMES = ["Oligodendrocyte/myelin","Olfactory sensory-input","Mitral/tufted-neuron",
         "GABAergic-interneuron","Endothelial/vascular","Astrocyte/glial"]
COLORS = ["#aa377b","#006ba1","#07805b","#996200","#287e9d","#814023"]
PROGRAMS = ["ECM","Myofibroblast","Epithelial_stress","SenMayo"]
SHORT = ["ECM","Myofibroblast","Epithelial\nstress","Senescence-\nassociated"]
SHIFTS = ["IPF_minus_HC_q90_CoSR","IPF_minus_HC_residual_q90"]
TEAL = "#087970"
PURPLE = "#7741a0"
# Coordinates of intact map fields in aspect-preserving thumbnails, before resizing.
SIZES = {2:(617,850),3:(671,850),4:(691,850),5:(720,810),6:(720,760)}

def read(name):
    return pd.read_csv(DATA / (name + ".csv"))

@lru_cache
def artwork(number):
    return Image.open(ROOT / f"assembly/inputs/Figure{number}.png").convert("RGBA")

class Layout:
    """Positions are PDF points from the top left at final manuscript width."""
    def __init__(self, height):
        self.h = height
        self.fig = plt.figure(figsize=(PAGE_WIDTH/72,height/72),facecolor="white")

    def axes(self,x,y,w,h):
        return self.fig.add_axes([x/PAGE_WIDTH,1-(y+h)/self.h,w/PAGE_WIDTH,h/self.h])

    def text(self,x,y,value,**kw):
        return self.fig.text(x/PAGE_WIDTH,1-y/self.h,value,va="center",**kw)

    def tag(self,x,y,s):
        self.text(x,y,s,weight="bold",fontsize=PANEL_SIZE)

    def crop(self,n,rect,box):
        im=artwork(n)
        w,h=SIZES[n]
        xy=tuple(round(k*im.size[i%2]/(w,h)[i%2]) for i,k in enumerate(rect))
        ax=self.axes(*box)
        ax.imshow(im.crop(xy),interpolation="none")
        ax.axis("off")
        return ax

    def bar(self,x,y,w,cmap,limits=(0,1),ticks=None,labels=None):
        ax=self.axes(x,y,w,5)
        ax.imshow(np.linspace(0,1,256)[None,:],cmap=cmap,extent=[*limits,0,1],aspect="auto")
        ax.set_yticks([])
        ax.set_xticks(limits if ticks is None else ticks)
        if labels: ax.set_xticklabels(labels)
        ax.tick_params(length=2,pad=1)
        return ax

    def save(self,n):
        OUT.mkdir(exist_ok=True,parents=True)
        self.fig.savefig(OUT / f"Figure{n}.pdf",dpi=300)
        plt.close(self.fig)

def key(fig,labels,clrs,x,y,columns=2):
    handles=[Patch(color=c,label=k) for k,c in zip(labels,clrs)]
    fig.fig.legend(handles=handles,loc="center",bbox_to_anchor=(x/PAGE_WIDTH,1-y/fig.h),
                   frameon=False,ncol=columns,columnspacing=1,handlelength=1)

def stage(ax,df,field,factor=1,values=False):
    med=[]; lo=[]; hi=[]
    for fs in range(4):
        arr=df.loc[df.FS==fs,field].dropna().to_numpy()*factor
        offset=np.linspace(-.10,.10,len(arr))
        ax.scatter(fs+offset,arr,s=10,facecolors="none",edgecolors="#586876",lw=.55)
        q,m,r=np.quantile(arr,[.25,.5,.75])
        lo.append(m-q); med.append(m); hi.append(r-m)
        if values:
            ax.annotate(f"{m:.1f}" if factor==100 else f"{m:.3f}",(fs,m),
                        xytext=(3 if fs<3 else -3,5),textcoords="offset points",
                        ha="left" if fs<3 else "right",fontsize=8)
    ax.errorbar(range(4),med,yerr=[lo,hi],fmt="o-",color=TEAL,ms=3,capsize=2,lw=1)
    ax.set_xticks(range(4),["FS0","FS1","FS2","FS3"]); ax.margins(x=.10,y=.16)

def figure2():
    f=Layout(658)
    rows=[(10,138),(170,298)]
    for row,(top,bottom) in enumerate(rows):
        f.text(10,68+row*120,NAMES[row],rotation=90,ha="center",fontsize=8)
        for col,(left,right) in enumerate([(47,167),(249,369),(451,571)]):
            x=30+col*155; y=15+row*120
            f.tag(x-7,y,chr(97+3*row+col))
            f.crop(2,(left,top,right,bottom),(x,y,112,110))
    for col,name in enumerate(["Smoothed program score","Region","CoSR magnitude"]):
        f.text(84+155*col,252,name,ha="center")
    f.bar(35,264,100,"viridis",labels=["Low","High"])
    key(f,["Core","Boundary","Outside"],["#ff7770","#e69f00","#00b7bc"],239,270,3)
    f.bar(345,264,100,"magma",labels=["Low","High"])
    f.tag(4,301,"g")
    df=read(MOB+"module_CoSR_with_per_module_domain_edge")
    for i,k in enumerate([5,4,3,2,1,0]):
        ax=f.axes(37+i%3*154,315+i//3*82,128,51)
        d=df[df.module==MODULES[k]]
        arr=[d.loc[d[group],"CoSR_magnitude"].dropna() for group in ["domain_edge_band","domain_interior"]]
        bp=ax.boxplot(arr,patch_artist=True,widths=.55,whis=1.5,
                     flierprops={"markersize":1,"marker":".","alpha":.45},
                     medianprops={"color":"#202830","linewidth":1})
        for patch,c in zip(bp["boxes"],["#fa8f87","#4cc1c7"]): patch.set_facecolor(c)
        ax.set_title(NAMES[k],fontsize=8)
        ax.set_xticks([1,2],["Boundary","Core"] if i>=3 else ["",""])
    f.text(5,379,"CoSR magnitude",rotation=90,ha="center")
    f.tag(4,485,"h"); f.tag(248,485,"i")
    ax=f.axes(39,495,168,91); d=read(MOB+"distance_to_per_module_domain_edge_CoSR_curve")
    for m,c in zip(MODULES,COLORS):
        g=d[d.module==m].sort_values("distance_bin")
        ax.plot(g.mean_distance_to_domain_edge,g.mean_CoSR_magnitude,".-",color=c,lw=1)
    ax.set(xlabel="Distance to Boundary",ylabel="Mean CoSR magnitude")
    key(f,NAMES,COLORS,136,631,2)
    ax=f.axes(348,498,122,90);d=read(MOB+"CoSR_high_vs_expression_high_per_module_edge_enrichment").set_index("module").loc[MODULES]
    for i,(col,c) in enumerate([("edge_fraction_CoSR_high","#f57670"),("edge_fraction_expression_high","#00aeb4")]):
        ax.barh(np.arange(6)+(i-.5)*.31,d[col],.29,color=c)
    ax.set_yticks(range(6),NAMES,fontsize=8);ax.invert_yaxis();ax.set_xlabel("Fraction within Boundary")
    key(f,["CoSR-high","Expression-high"],["#f57670","#00aeb4"],389,627,1)
    f.save(2)

def figure3():
    f=Layout(637)
    for row,(top,bottom) in enumerate([(16,184),(195,362)]):
        y=12+row*123; f.tag(3,y+4,chr(97+row))
        f.text(15,y+53,NAMES[row],rotation=90,ha="center",fontsize=8)
        for col,(left,right) in enumerate([(62,202),(254,422),(469,637)]):
            f.crop(3,(left,top,right,bottom),(24+col*153,y,142,114))
    f.bar(31,254,112,"plasma",ticks=[0,.5,1]);f.text(87,279,"|cosine|",ha="center")
    key(f,["CoSR vector","Expression-gradient vector"],["#0072b2","#d55e00"],327,263)
    f.tag(3,300,"c");f.tag(249,300,"d")
    a=read(MOB+"module_CoSR_gradient_alignment_by_spot")
    cut=read(MOB+"module_CoSR_gradient_alignment_by_localR2_cutoff")
    ax=f.axes(105,309,125,98);right=f.axes(289,309,179,98)
    grid=np.linspace(0,1,401)
    for j,(m,c) in enumerate(zip(MODULES,COLORS)):
        sub=a[a.module==m];v=sub.abs_cosine_similarity.dropna().values
        assert len(v)==1185
        kde=gaussian_kde(v,bw_method="scott");rho=kde(grid)+kde(-grid)+kde(2-grid)
        width=.42*rho/max(rho);ax.fill_between(grid,j-width,j+width,color=c,alpha=.72)
        q,mid,r=np.quantile(v,[.25,.5,.75]);ax.plot([q,r],[j,j],color="#202020",lw=1.6)
        ax.scatter(mid,j,s=8,c="white",edgecolors="#333",linewidths=.4,zorder=3)
        d=cut[cut.module==m].sort_values("localR2_cutoff");right.plot(d.localR2_cutoff,d.median_abs_cosine_similarity,".-",color=c,lw=1)
    ax.set_yticks(range(6),NAMES,fontsize=8);ax.invert_yaxis();ax.set(xlim=(0,1.02),xlabel="|cosine|")
    right.set(xlabel="Local R² cutoff",ylabel="Median |cosine|")
    key(f,NAMES,COLORS,244,451,3);f.tag(3,475,"e")
    for j,(m,c) in enumerate(zip(MODULES,COLORS)):
        ax=f.axes(38+155*(j%3),487+67*(j//3),129,47)
        z=a.loc[a.module==m,["gradient_magnitude","CoSR_magnitude"]].dropna()
        x,y=z.to_numpy().T; slope,inter=np.polyfit(x,y,1); xx=np.linspace(x.min(),x.max(),120)
        pred=inter+slope*xx; s2=np.sum((y-inter-slope*x)**2)/(len(x)-2)
        delta=t.ppf(.975,len(x)-2)*np.sqrt(s2*(1/len(x)+(xx-x.mean())**2/np.sum((x-x.mean())**2)))
        ax.scatter(x,y,s=.8,lw=0,color=c,alpha=.35,rasterized=True)
        ax.fill_between(xx,pred-delta,pred+delta,color=c,alpha=.2);ax.plot(xx,pred,color=c,lw=1)
    f.text(6,548,"CoSR magnitude",ha="center",rotation=90)
    f.text(245,629,"Gradient magnitude of smoothed program score",ha="center")
    f.save(3)

def figure4():
    f=Layout(624)
    data=read("biological_unit_CoSR_remodeling_metrics_primary")
    d=data[data.program=="ECM"].sort_values(["subject_alias","tissue_alias"])
    assert len(d)==17
    metrics=[("mean_program_score","Mean ECM program score",1),
             ("median_CoSR_norm_reliable","Median normalized\nCoSR magnitude",1),
             ("q90_CoSR_norm_reliable","q90 normalized\nCoSR magnitude",1),
             ("fraction_active_eligible_spots","HC95-active fraction (%)",100)]
    for i,(field,name,k) in enumerate(metrics):
        x,y=51+(i%2)*238,17+(i//2)*127
        f.tag(x-46,y-7,chr(97+i));ax=f.axes(x,y,180,90);stage(ax,d,field,k,True)
        ax.set_ylabel(name)
    f.tag(5,266,"e");ax=f.axes(51,280,418,90)
    for fs,c in zip([1,2,3],[PURPLE,TEAL,"#ac5100"]):
        sub=d[d.FS==fs];ax.scatter(sub.mean_program_score,100*sub.fraction_active_eligible_spots,s=16,color=c,label=f"FS{fs}")
        for r in sub.itertuples():
            if r.tissue_alias in ("TD013","TD031"):
                ax.annotate(r.tissue_alias,(r.mean_program_score,100*r.fraction_active_eligible_spots),xytext=(4,3),textcoords="offset points")
    ax.set(xlabel="ECM burden",ylabel="HC95-active fraction (%)");ax.legend(ncol=3,loc="upper right",frameon=False)
    f.tag(5,415,"f")
    for j,(x,rect,title) in enumerate([(35,(55,629,262,839),"TD031 FS2 · V10T03-281-B1"),(268,(438,629,646,839),"TD013 FS3 · V19S23-092-D1")]):
        f.text(x+85,421,title,ha="center");f.crop(4,rect,(x,432,168,150))
    f.bar(178,598,125,"magma",limits=(0,.12),ticks=[0,.06,.12])
    f.text(241,587,"Normalized CoSR magnitude",ha="center")
    f.save(4)

def figure5():
    f=Layout(650)
    d=read("four_axis_biological_unit_state_robust_z")
    fields=["ECM_burden","local_coupling","ECM_remodeling","Epithelial_specific_remodeling"]
    series=["ECM burden","Local coupling","ECM remodeling","Epithelial residual"]
    palette=["#476e9e","#4a9793","#bf6800","#00708e"]
    z=d[fields].to_numpy()
    f.tag(3,10,"a");f.tag(303,10,"b");ax=f.axes(95,20,168,244)
    norm=colors.TwoSlopeNorm(0,z.min(),z.max())
    heat=ax.imshow(z,cmap="RdBu",norm=norm,aspect="auto",interpolation="none")
    ax.set_yticks(range(len(d)),d.unit_label,fontsize=8)
    ax.set_xticks(range(4),["ECM\nburden","Local\ncoupling","ECM\nremodeling","Epithelial-\nspecific\nremodeling"],fontsize=8)
    ax.tick_params(length=0,pad=2)
    for (i,j),v in np.ndenumerate(z):
        rgb=heat.cmap(norm(v))[:3]; lin=[u/12.92 if u<=.04045 else ((u+.055)/1.055)**2.4 for u in rgb]
        ax.text(j,i,f"{v:.2f}",ha="center",va="center",fontsize=8,color="black" if np.dot(lin,[.2126,.7152,.0722])>.179 else "white")
    cb=f.fig.colorbar(heat,cax=f.axes(270,62,6,160));cb.set_label("Robust z")
    for j,tissue in enumerate(["TD031","TD021A","TD022"]):
        ax=f.axes(337,26+j*84,134,50)
        vals=d[d.tissue_alias==tissue][fields].iloc[0]
        ax.bar(range(4),vals,color=palette);ax.axhline(0,color="#303b43",lw=.6)
        ax.set_xticks([]);ax.set_ylabel("Robust z");ax.set_title(tissue,fontsize=9)
    key(f,series,palette,389,282,2)
    for j,(sample,section,left,right) in enumerate([("TD031 · FS2","V10T03-281-B1",59,242),("TD021A · FS1","V10T03-280-B1",281,473),("TD022 · FS3","V10T03-280-D1",509,700)]):
        x=30+j*150;f.tag(x-9,322,chr(99+j))
        f.text(x+62,323,sample,ha="center");f.text(x+62,337,section,ha="center",fontsize=8)
        # Section percentages are already part of the archived tissue tiles.
        for row,(top,bottom) in enumerate([(404,591),(611,797)]):
            f.crop(5,(left,top,right,bottom),(x,356+row*151,136,130))
    f.text(9,424,"ECM HC95-active",ha="center",rotation=90)
    f.text(9,573,"Epithelial-residual HC95-active",ha="center",rotation=90)
    f.save(5)

def figure6():
    f=Layout(645)
    real=read("real_program_empirical_null_results")
    f.tag(3,9,"a");f.tag(257,9,"b");ax=f.axes(41,25,186,105)
    for j,(stat,col) in enumerate(zip(SHIFTS,[TEAL,PURPLE])):
        vals=real[real.statistic==stat].set_index("program").loc[PROGRAMS].empirical_percentile
        xpos=np.arange(4)+(j-.5)*.34
        ax.bar(xpos,vals,width=.33,color=col)
        for x,v in zip(xpos,vals):ax.text(x,v+.012,f"{v:.2f}",ha="center",fontsize=8)
    ax.axhline(.95,color="#626e76",ls="--",lw=.65);ax.set_ylim(0,1.13)
    ax.set_xticks(range(4),SHORT,fontsize=8);ax.set_ylabel("Matched-null percentile")
    key(f,["Magnitude shift","Residual shift"],[TEAL,PURPLE],132,176)
    ax=f.axes(295,25,171,105)
    d=read("Fig6C_reconstructed_source_values").set_index("program")
    for m,label in zip(PROGRAMS,SHORT):
        r=d.loc[m];ax.scatter(r.shared_raw,r.residual_raw,s=15,color=TEAL)
        ax.annotate(label.replace("\n"," "),(r.shared_raw,r.residual_raw),xytext=(3,4),textcoords="offset points",fontsize=8)
    ax.set(xlim=(.32,1.11),ylim=(-.03,.53),xlabel="Shared-template correlation",ylabel="IPF–HC q90 residual shift")
    f.tag(3,203,"c");d=read("biological_unit_continuous_and_HC_referenced_coupling")
    for j,(field,name) in enumerate([("median_coupling_beta","Median coupling"),("q90_coupling_beta","q90 coupling"),("fraction_coupling_HC95","HC95-active fraction")]):
        ax=f.axes(32+j*161,220,122,80);stage(ax,d,field);ax.set_title(name)
    f.tag(3,335,"d");ax=f.axes(210,330,246,77)
    d=read("figure6_support/Figure6D_IPF_Jaccard_overlap").iloc[[1,2,0]]
    for j,r in enumerate(d.itertuples()):
        ax.barh(j,r.median_jaccard,color=[TEAL,PURPLE,"#c26810"][j],height=.55)
        ax.plot([r.q25_jaccard,r.q75_jaccard],[j,j],color="#273947",lw=1)
        ax.scatter(r.median_jaccard,j,s=12,c="white",edgecolors="#273947")
    ax.set_yticks(range(3),["HC95 coupling-active\nvs ECM HC95-active","HC95 coupling-active\nvs epithelial-residual HC95-active","ECM HC95-active\nvs epithelial-residual HC95-active"]);ax.invert_yaxis();ax.set_xlabel("Jaccard index")
    for j,(left,right,txt) in enumerate([(17,240,"Local coupling"),(251,474,"ECM HC95-active"),(486,708,"Four-state decomposition")]):
        x=5+159*j;f.tag(x,438,chr(101+j));f.text(x+78,439,txt,ha="center",fontsize=8)
        f.crop(6,(left,461,right,686),(x,449,151,142))
    # Keep the original threshold marker and place the archived tick values
    # at their corresponding positions on the saved color strip.
    f.crop(6,(39,693,220,704),(12,597,132,8))
    for j in range(7):
        f.text(12+(62.4+24.4*j-39)*132/181,612,f"{.30+.05*j:.2f}",ha="center",fontsize=8)
    f.text(78,625,"Coupling coefficient",ha="center",fontsize=8)
    f.text(78,638,"HC95 = 0.4196",ha="center",fontsize=8)
    counts=read("figure6_support/Figure6E-G_TD032A_map_summary").iloc[0]
    cols=["#bdc3c9","#007c75","#e78b2c","#67468c"]
    ax=f.axes(162,598,308,12);start=0
    for j,(k,c) in enumerate(zip(["neither","coupling_only","ECM_only","both"],cols)):
        v=counts["fraction_"+k];ax.barh(0,v,left=start,height=1,color=c)
        ax.text(start+v/2,0,f"{100*v:.1f}%",ha="center",va="center",color="white" if j in (1,3) else "black",fontsize=8);start+=v
    ax.set(xlim=(0,1),ylim=(-.5,.5));ax.axis("off")
    key(f,["Neither","Coupling only","ECM only","Both"],cols,320,628,4)
    f.save(6)
