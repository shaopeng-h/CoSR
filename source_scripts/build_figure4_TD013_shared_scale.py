"""Render-only Figure 4. Dependencies: numpy pandas pillow matplotlib pyreadr.
Inputs in --input-dir; preserves input files and all experimental results.
G1/G2 use a shared full-range magma scale; cyan outlines use saved active flags.
"""
from pathlib import Path
import argparse
import pyreadr
import json
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path(__file__).resolve().parents[1]/'source_data')
    p.add_argument('--out-dir',type=Path,default=Path(__file__).parent/'outputs/figure4_TD013')
    a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    units=pd.read_csv(a.input_dir/'biological_unit_CoSR_remodeling_metrics_primary.csv')
    units=units[units.program.eq('ECM')]
    stage=pd.read_csv(a.input_dir/'stage_summary_CoSR_remodeling_primary.csv')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':16,'axes.labelsize':18,'axes.titlesize':20,'xtick.labelsize':16,'ytick.labelsize':16,'axes.spines.top':False,'axes.spines.right':False})
    fig=plt.figure(figsize=(16,19),facecolor='white')
    specs=[('B','mean_program_score','ECM burden','Mean program score',1),('C','median_CoSR_norm_reliable','Median normalized CoSR magnitude','Median normalized CoSR\nmagnitude',1),('D','q90_CoSR_norm_reliable','q90 normalized CoSR magnitude','q90 normalized CoSR\nmagnitude',1),('E','fraction_active_eligible_spots','HC95-active fraction','HC95-active fraction (%)',100)]
    boxes=[[.10,.785,.365,.16],[.60,.785,.365,.16],[.10,.535,.365,.16],[.60,.535,.365,.16]]
    for (letter,metric,title,ylabel,scale),box in zip(specs,boxes):
        ax=fig.add_axes(box)
        rows=stage[stage.program.eq('ECM') & stage.metric.eq(metric)].sort_values('FS')
        for r in rows.itertuples():
            u=units[units.FS.eq(r.FS)].sort_values(['subject_alias','tissue_alias'])
            v=u[metric].dropna().to_numpy()*scale
            assert len(v)==r.n_biological_units
            np.testing.assert_allclose(np.quantile(v,[.25,.5,.75]),np.array([r.q25,r.median,r.q75])*scale,rtol=1e-12,atol=1e-12)
            ax.scatter(r.FS+np.linspace(-.10,.10,len(v)),v,s=65,facecolors='none',edgecolors='#60717a',lw=1.3,alpha=.75,zorder=3)
        x=rows.FS.to_numpy();y=rows['median'].to_numpy()*scale
        ax.errorbar(x,y,yerr=[y-rows.q25.to_numpy()*scale,rows.q75.to_numpy()*scale-y],fmt='o-',color='#1c9a8c',ecolor='#7aa6a0',lw=2.3,ms=8,capsize=5,zorder=4)
        for xi,yi in zip(x,y):
            ax.annotate(f'{yi:.1f}' if scale==100 else f'{yi:.3f}',(xi,yi),xytext=(9 if xi<3 else -9,10),textcoords='offset points',ha='left' if xi<3 else 'right',fontsize=13)
        ax.set_title(title,pad=19,weight='bold');ax.set_xlabel('Fibrosis score');ax.set_ylabel(ylabel.replace('Normalized CoSR magnitude','Normalized CoSR\nmagnitude'))
        ax.set_xticks([0,1,2,3],['FS0','FS1','FS2','FS3']);ax.set_xlim(-.3,3.3)
        lo,hi=ax.get_ylim();ax.set_ylim(lo,hi+(hi-lo)*.18)
        ax.grid(axis='y',color='#e7edf3',lw=.8);ax.set_axisbelow(True)
        fig.text(box[0]-.06,box[1]+box[3]+.014,letter,fontsize=28,weight='bold')
    ax=fig.add_axes([.10,.32,.865,.135])
    for fs,c in [(1,'#8f68c9'),(2,'#27a89c'),(3,'#ef9148')]:
        u=units[units.condition.eq('IPF') & units.FS.eq(fs)]
        ax.scatter(u.mean_program_score,100*u.fraction_active_eligible_spots,s=105,color=c,label=f'FS{fs}',edgecolors='white',lw=.8,zorder=3)
        for r in u.itertuples():
            if r.tissue_alias in ['TD031','TD013']:
                ax.annotate(r.tissue_alias,(r.mean_program_score,100*r.fraction_active_eligible_spots),xytext=(9,9),textcoords='offset points',fontsize=16)
    ax.set_xlabel('ECM burden');ax.set_ylabel('HC95-active fraction (%)')
    ax.grid(color='#e7edf3');ax.set_axisbelow(True);ax.legend(frameon=False,ncol=3,loc='upper right')
    ax.margins(x=.09,y=.17);fig.text(.04,.47,'F',fontsize=28,weight='bold')
    section=pd.read_csv(a.input_dir/'section_level_CoSR_remodeling_metrics_primary.csv')
    maps=[]
    for sample,label,box in [
        ('V10T03-281-B1','G1',[.025,.013,.41,.255]),
        ('V19S23-092-D1','G2',[.58,.013,.41,.255])]:
        folder = a.input_dir / 'lung_sections' / sample
        img = folder / 'tissue_lowres_image.png'
        d=next(iter(pyreadr.read_r(str(folder/(sample+'_coupling_and_CoSR_spot_metrics.rds'))).values()))
        assert set(d.sample_safe) == {sample}
        d=d[d.component_eligible.eq(True)].copy()
        r=section[section.sample_safe.eq(sample)&section.program.eq('ECM')].iloc[0]
        assert len(d)==r.n_component_eligible
        assert int(d.ECM_CoSR_active.sum())==r.n_active_spots
        np.testing.assert_allclose(d.ECM_score.mean(),r.mean_program_score)
        im=Image.open(img).convert('RGB')
        maps.append((sample,d,r,im,label,box,img))
    # Common scale covers every finite eligible value in BOTH maps, without clipping.
    vmax=max(float(d.ECM_CoSR_norm.max()) for _,d,_,_,_,_,_ in maps)
    vmax=np.ceil(vmax/0.01)*0.01
    norm=Normalize(0,vmax);cmap=plt.get_cmap('magma')
    audit=[]
    for sample,d,r,im,label,box,img in maps:
        ax=fig.add_axes(box)
        w,h=im.size
        ax.imshow(im,extent=(0,w,h,0),origin='upper')
        ax.scatter(d.pixel_x_lowres,d.pixel_y_lowres,c=d.ECM_CoSR_norm,cmap=cmap,norm=norm,s=7.5,linewidths=0,alpha=1)
        active=d[d.ECM_CoSR_active.eq(True)]
        ax.scatter(active.pixel_x_lowres,active.pixel_y_lowres,s=12,facecolors='none',edgecolors='#00d7e8',linewidths=.65)
        ax.set_xlim(0,w);ax.set_ylim(h,0);ax.set_aspect('equal');ax.axis('off')
        fig.text(box[0],.266,label,fontsize=26,weight='bold')
        audit.append({'panel':label,'sample':sample,'image':str(img),'n_eligible':len(d),'n_active':len(active),'n_reliable_from_section_table':int(r.n_reliable_spots),'mean_score':float(r.mean_program_score),'scale':[0,float(vmax)]})
    cbax=fig.add_axes([.482,.074,.015,.125])
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cbax)
    cb.set_ticks(np.arange(0,vmax+.00001,.03));cb.ax.tick_params(labelsize=14)
    fig.text(.51,.233,'Normalized CoSR\nmagnitude',ha='center',va='top',fontsize=16)
    (a.out_dir/'Figure4_render_audit.json').write_text(json.dumps({'maps':audit,'display':'All eligible finite normalized values; cyan outlines are saved ECM_CoSR_active flags. No per-spot reliability mask inferred.','G2_selection':'V19S23-092-D1: greater reliable coverage than other TD013 replicate.','F':'All IPF biological units retained; only annotation changed to TD013.','H&E':'Full lowres images retained; hires image not needed for lowres-coordinate rendering.'},indent=2),encoding='utf-8')
    fig.savefig(a.out_dir/'Figure4_TD013_shared_scale.png',dpi=250)
    fig.savefig(a.out_dir/'Figure4_TD013_shared_scale_small.png',dpi=90)
    plt.close(fig)

if __name__=='__main__':main()
