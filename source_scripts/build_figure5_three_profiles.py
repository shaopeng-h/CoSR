"""Render Figure 5 from saved results only. No refitting or threshold changes.
Run: python build_figure5_three_profiles.py --input-dir inputs --out-dir panels
Dependencies: numpy pandas matplotlib pillow pyreadr.
"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
import pyreadr
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Patch

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir',type=Path,default=Path(__file__).resolve().parents[1]/'source_data')
    ap.add_argument('--out-dir',type=Path,default=Path(__file__).parent/'panels')
    a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    files=['four_axis_biological_unit_state_raw.csv','four_axis_biological_unit_state_robust_z.csv','section_level_continuous_and_HC_referenced_coupling.csv']
    raw,z,sec=[pd.read_csv(a.input_dir/f) for f in files]
    fields=['ECM_burden','local_coupling','ECM_remodeling','Epithelial_specific_remodeling']
    names=['ECM burden','Local senescence–ECM\ncoupling (q90)','ECM remodeling','Epithelial-specific\nremodeling']
    colors=['#4c78a8','#72b7b2','#e87500','#007eb2']
    for f in fields:
        x=raw[f].to_numpy();m=np.median(x);v=1.4826*np.median(abs(x-m))
        np.testing.assert_allclose((x-m)/v,z[f],atol=1e-12)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.spines.top':False,'axes.spines.right':False})
    fig=plt.figure(figsize=(16,18),facecolor='white')
    ax=fig.add_axes([.17,.685,.34,.275])
    mat=z[fields].to_numpy()
    cmap=LinearSegmentedColormap.from_list('relative',['#914039','#ffffff','#413990'])
    lim=float(np.max(abs(mat)))
    hm=ax.imshow(mat,aspect='auto',cmap=cmap,norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim))
    ax.set_yticks(range(len(z)),z.unit_label,fontsize=10)
    ax.set_xticks(range(4),names,rotation=25,ha='right',fontsize=11)
    ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    for i in range(len(z)):
        for j in range(4):ax.text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center',fontsize=10,color='white' if abs(mat[i,j])>1.8 else '#222222')
    ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,len(z),1),minor=True)
    ax.grid(which='minor',color='white',linewidth=1);ax.tick_params(which='minor',length=0)
    ca=fig.add_axes([.53,.735,.012,.16]);cb=fig.colorbar(hm,cax=ca);cb.ax.tick_params(labelsize=10);ca.set_title('Robust z',fontsize=11,pad=9)
    fig.text(.025,.973,'A',weight='bold',fontsize=25)
    fig.text(.61,.973,'B',weight='bold',fontsize=25)
    reps=[('TD031',2,'ECM remodeling-dominant'),('TD021A',1,'Epithelial-specific'),('TD022',3,'Mixed remodeling')]
    for (tissue,fs,title),yy in zip(reps,[.885,.795,.705]):
        bx=fig.add_axes([.65,yy,.32,.055]);r=z[z.tissue_alias.eq(tissue)&z.FS.eq(fs)].iloc[0]
        bx.bar(range(4),r[fields].to_numpy(dtype=float),color=colors,width=.65)
        bx.axhline(0,color='#888888',lw=.8);bx.set_ylim(-1,2);bx.set_yticks([-1,0,1,2]);bx.set_xticks([])
        bx.set_title(title+'  ·  '+tissue,fontsize=14,pad=8,weight='bold');bx.set_ylabel('Robust z',fontsize=11)
        bx.grid(axis='y',color='#eeeeee');bx.set_axisbelow(True)
    # Preserve the physical size of the upper A/B block on a shorter canvas.
    for axis in fig.axes:
        x,y,w,h=axis.get_position().bounds
        axis.set_position([x,1-(1-y)*22/18,w,h*22/18])
    for text in fig.texts:
        x,y=text.get_position();text.set_position((x,1-(1-y)*22/18))
    fig.legend([Patch(facecolor=c) for c in colors],[n.replace('\n',' ') for n in names],loc='upper left',bbox_to_anchor=(.645,1-(1-.695)*22/18),frameon=False,fontsize=11,ncol=1,handlelength=1)
    fig.text(.027,.385,'ECM HC95-active spots',ha='center',va='center',rotation=90,fontsize=17,color=colors[2],weight='bold')
    fig.text(.027,.130,'Epithelial-residual\nHC95-active spots',ha='center',va='center',rotation=90,fontsize=17,color=colors[3],weight='bold')
    samples=[('C','TD031','V10T03-281-B1',.065),('D','TD021A','V10T03-280-B1',.38),('E','TD022','V10T03-280-D1',.695)]
    audit=[]
    for label,tissue,sample,xx in samples:
        folder = Path('lung_sections') / sample
        img = (folder / 'tissue_lowres_image.png').as_posix()
        rds = (folder / f'{sample}_coupling_and_CoSR_spot_metrics.rds').as_posix()
        files.extend([rds, img])
        d=next(iter(pyreadr.read_r(str(a.input_dir/rds)).values()))
        assert set(d.sample_safe)=={sample}
        d=d[d.component_eligible.eq(True)].copy();r=sec[sec.sample_safe.eq(sample)].iloc[0]
        assert len(d)==r.n_component_eligible
        im=Image.open(a.input_dir/img).convert('RGB');w,h=im.size
        fig.text(xx,.528,label,fontsize=25,weight='bold')
        fig.text(xx+.04,.533,f'{tissue} · FS{int(r.FS)}',fontsize=14,weight='bold')
        fig.text(xx+.04,.515,sample,fontsize=12)
        item={'panel':label,'sample':sample,'tissue':tissue,'image':img,'eligible':len(d)}
        for yy,col,source,color in [(.270,'ECM_CoSR_active','fraction_ECM_CoSR_active',colors[2]),(.015,'Epithelial_specific_active','fraction_Epithelial_specific_active',colors[3])]:
            active=d[col].eq(True);fraction=float(active.mean());np.testing.assert_allclose(fraction,r[source],atol=1e-12)
            mx=fig.add_axes([xx,yy,.29,.23]);mx.imshow(im,extent=(0,w,h,0),origin='upper',alpha=.48)
            mx.scatter(d.pixel_x_lowres,d.pixel_y_lowres,s=2,color='#9c9c9c',alpha=.28,linewidths=0)
            mx.scatter(d.loc[active,'pixel_x_lowres'],d.loc[active,'pixel_y_lowres'],s=8,color=color,linewidths=0)
            mx.set_xlim(0,w);mx.set_ylim(h,0);mx.set_aspect('equal');mx.axis('off')
            pct=f'{100*fraction:.1f}%' if fraction>=.001 else f'{100*fraction:.3f}%'
            mx.text(.01,.99,pct,transform=mx.transAxes,ha='left',va='top',fontsize=17,weight='bold',color=color,bbox={'facecolor':'white','alpha':.92,'edgecolor':'none','pad':3})
            item[col]={'n_active':int(active.sum()),'fraction':fraction}
        audit.append(item)
    fig.savefig(a.out_dir/'Figure5_three_profiles.png',dpi=250)
    fig.savefig(a.out_dir/'Figure5_three_profiles_preview.png',dpi=90)
    plt.close(fig)
    for n in ['Figure5_three_profiles.png','Figure5_three_profiles_preview.png']:
        with Image.open(a.out_dir/n) as check:check.load()
    report={'panels':audit,'A':'All 17 original four-axis rows and values retained; no additional warning mark. TD042 ECM reliability limitation remains relevant to interpretation.','B':'TD031, TD021A, TD022 actual unit profiles; TD042 profile removed.','D_change':'Switched from V10T31-015-B1 to V10T03-280-B1 within TD021A. This is a display revision, not a new unit selection. Technical-repeat differences must be reported; second replicate not redrawn because its RDS is unavailable.','layout':'C, D, E columns; upper ECM row, lower epithelial-residual row; full image retained.', 'display':'Saved binary active flags, consistent sizes/colors and full-tissue images. Gray means not marked active, not proven biologically inactive. No continuous intensity colorbars.','F':'Removed; historical four-prototype selection not rewritten.','inputs':{f:hashlib.sha256((a.input_dir/f).read_bytes()).hexdigest() for f in files}}
    (a.out_dir/'Figure5_revision_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')

if __name__=='__main__':main()
