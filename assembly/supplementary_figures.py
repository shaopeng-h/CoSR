"""Rebuild supplementary artwork. S1 uses the released study's saved map sheet."""
from pathlib import Path
import argparse
import numpy as np
import matplotlib.pyplot as plt
from PIL import Image
from journal_figures import (Layout, ROOT, MOB, read, MODULES, NAMES, COLORS,
                            PROGRAMS, SHORT, SHIFTS, TEAL, PURPLE, key, configure_type)

def supplementary_one(sheet):
    f=Layout(574)
    with Image.open(sheet) as im:
        for row,k in enumerate([0,1,2,3,5,4]):
            y=23+row*83
            f.tag(3,y+4,chr(97+row));f.text(16,y+37,NAMES[k],fontsize=8,rotation=90,ha="center")
            for j,left in enumerate([71,207,342]):
                # Reference coordinates on a 454 x 950 preview of the intact sheet.
                top=28+146.25*row; xy=(left,top,left+86,top+120)
                rect=tuple(round(v*im.size[i%2]/(454,950)[i%2]) for i,v in enumerate(xy))
                ax=f.axes(34+153*j,y,126,80)
                ax.imshow(im.crop(rect),interpolation="none");ax.axis("off")
    for j,name in enumerate(["Smoothed program score","Region","CoSR magnitude"]):
        f.text(97+j*153,10,name,ha="center",weight="bold")
    for j,c in [(0,"viridis"),(2,"magma")]:
        f.bar(45+153*j,533,104,c,labels=["Low","High"])
    key(f,["Core","Boundary","Outside"],["#ff7770","#e69f00","#00b7bc"],251,540,3)
    return f

def supplementary_two():
    f=Layout(286)
    data=read(MOB+"module_CoSR_gradient_alignment_by_spot")
    for j,k in enumerate([0,1,2,3,5,4]):
        ax=f.axes(37+j%3*153,24+j//3*120,123,84);f.tag(24+j%3*153,10+j//3*120,chr(97+j))
        v=np.sort(data.loc[data.module==MODULES[k],"cosine_similarity"].dropna().to_numpy())
        assert len(v)==1185
        ax.step(v,np.arange(1,len(v)+1)/len(v),where="post",color=COLORS[k],lw=1.1)
        ax.axvline(0,ls="--",lw=.7,color="#626e75")
        ax.set(xlim=(-1,1),ylim=(0,1.02),xticks=[-1,0,1],yticks=[0,.5,1])
        ax.set_title(NAMES[k],fontsize=8)
        ax.text(.035,.91,f"n = {len(v):,}\nPositive: {100*np.mean(v>0):.1f}%",transform=ax.transAxes,va="top",fontsize=8)
    f.text(5,134,"Cumulative fraction of spots",rotation=90,ha="center")
    f.text(245,267,"Signed cosine similarity",ha="center")
    return f

def supplementary_three():
    f=Layout(308)
    values=read("real_and_null_program_level_statistics")
    ranks=read("real_program_empirical_null_results")
    for row,(stat,col,title) in enumerate(zip(SHIFTS,[TEAL,PURPLE],["Normalized CoSR magnitude","Program-specific CoSR residual"])):
        whole=values[stat].dropna()
        # All programs share histogram edges and axis limits within each row.
        bins=np.linspace(whole.min(),whole.max(),19)
        ymax=max(np.histogram(values.loc[(values.program==p)&(~values.is_real),stat],bins)[0].max() for p in PROGRAMS)
        f.text(243,10+row*136,title,ha="center",weight="bold")
        for j,prog in enumerate(PROGRAMS):
            ax=f.axes(31+j*115,38+row*136,98,76)
            sub=values[values.program==prog];v=sub.loc[~sub.is_real,stat].dropna()
            assert len(v)==100
            val=sub.loc[sub.is_real,stat].item()
            rank=ranks.loc[(ranks.program==prog)&(ranks.statistic==stat),"empirical_percentile"].item()
            ax.hist(v,bins=bins,color="#b8c2ca",edgecolor="white",lw=.25)
            ax.axvline(0,ls=":",color="#5c6770",lw=.6);ax.axvline(val,color=col,lw=1.25)
            ax.set_ylim(0,ymax*1.30);ax.set_xlim(bins[0],bins[-1])
            ax.locator_params(axis="x",nbins=3)
            if j:ax.tick_params(labelleft=False)
            if not row:ax.set_title(SHORT[j].replace("-\n","-").replace("\n"," "),fontsize=8)
            ax.text(.025,.97,chr(97+4*row+j),transform=ax.transAxes,weight="bold",fontsize=11,va="top")
            ax.text(.025,.77,f"Rank {rank:.2f}\nReal {val:.3f}",transform=ax.transAxes,fontsize=8,va="top")
    f.text(5,141,"Number of random gene sets",rotation=90,ha="center")
    f.text(244,286,"IPF–HC q90 difference",ha="center")
    return f

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--s1-sheet",type=Path,default=ROOT/"assembly/inputs/Supplementary1.webp",help="Original 2640 x 5520 Supplementary Figure 1 map sheet")
    ap.add_argument("--output",type=Path,default=ROOT/"figures/supplementary")
    args=ap.parse_args();args.output.mkdir(exist_ok=True,parents=True)
    configure_type()
    for i,f in enumerate([supplementary_one(args.s1_sheet),supplementary_two(),supplementary_three()],1):
        f.fig.savefig(args.output/f"Supplementary_Figure_{i}.pdf",dpi=300);plt.close(f.fig)
