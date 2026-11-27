"""Render only. Usage: python build_figure3_complete.py --input-dir upload --output-dir outputs/figure3_complete
Inputs are immutable saved CSV/PNG files; no experimental models are refitted.
"""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from scipy.stats import t

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input-dir',type=Path,required=True)
    ap.add_argument('--output-dir',type=Path,required=True)
    args=ap.parse_args(); src=args.input_dir; out=args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(src/'module_CoSR_gradient_alignment_by_spot.csv')
    c=pd.read_csv(src/'coords_used_for_transition_biology.csv')
    img=plt.imread(src/'tissue_lowres_image.png'); h,w=img.shape[:2]
    assert not c['sample'].duplicated().any()
    assert not d[['sample','module']].duplicated().any()
    uv=c[['u_tissue','v_tissue']].to_numpy()
    xy=np.c_[c.pixel_x_lowres,h-c.pixel_y_lowres]
    # Recover the existing affine coordinate relation, not a new biological model.
    design=np.c_[uv,np.ones(len(uv))]
    affine=np.linalg.lstsq(design,xy,rcond=None)[0]
    err=float(np.max(np.abs(design@affine-xy)))
    assert err<1e-7, f'Coordinate relation is not affine: {err}'
    # Slopes transform by the inverse transpose (as in render_figure3_repair.R).
    slope_transform=np.linalg.inv(affine[:2]).T
    names=[('B','Oligodendrocyte_myelin','Oligodendrocyte/myelin'),
           ('C','Olfactory_sensory_input','Olfactory sensory-input')]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':16,'pdf.fonttype':42})
    fig=plt.figure(figsize=(15,19))
    gs=fig.add_gridspec(2,3,left=.065,right=.97,bottom=.575,top=.98,wspace=.10,hspace=.08,
                        width_ratios=[.9,1,1])
    audit={'coordinate_max_error_pixels':err,'slope_transform':slope_transform.tolist(),
           'ROI_rule':'100 x 100 lowres pixels; eligible spot-centred square with most eligible arrows; ties follow saved row order',
           'arrow_selection':'original high20 and localR2>=0.10 eligibility; spatial thinning >=12 pixels in saved row order, no cosine-based selection',
           'arrow_display_length_pixels':10,'panels':{}}
    exports=[]
    for row,(label,module,title) in enumerate(names):
        p=d[d.module==module].copy()
        ref=c.set_index('sample').loc[p['sample']]
        assert np.allclose(p[['u_tissue','v_tissue']],ref[['u_tissue','v_tissue']],rtol=0,atol=1e-10)
        assert np.allclose(p[['pixel_x_lowres','pixel_y_lowres']],ref[['pixel_x_lowres','pixel_y_lowres']],rtol=0,atol=1e-8)
        p['px']=p.pixel_x_lowres; p['py']=h-p.pixel_y_lowres
        q=p[np.isfinite(p[['CoSRu','CoSRv','gradient_u','gradient_v','localR2','CoSR_magnitude']]).all(axis=1)&p.CoSR_high_top20&(p.localR2>=.10)].copy()
        assert np.array_equal(p.CoSR_high_top20,p.CoSR_magnitude>=p.CoSR_magnitude.quantile(.8))
        pos=q[['px','py']].to_numpy()
        counts=(np.abs(pos[:,None,:]-pos[None,:,:]).max(axis=2)<=50).sum(axis=1)
        center=pos[np.argmax(counts)]; lo=center-50; hi=center+50
        region=q[(np.abs(pos-center)<=50).all(axis=1)]
        keep=[]; locations=[]
        for idx,z in region.iterrows():
            point=np.array([z.px,z.py])
            if not locations or min(np.linalg.norm(point-t) for t in locations)>=12:
                keep.append(idx); locations.append(point)
        sel=region.loc[keep].copy(); sel['panel']=label; exports.append(sel)
        for col in range(3):
            ax=fig.add_subplot(gs[row,col])
            ax.imshow(img,extent=[0,w,0,h],origin='upper',alpha=1 if col==0 else .48)
            if col==0:
                sc=ax.scatter(p.px,p.py,c=p.abs_cosine_similarity,cmap='plasma',vmin=0,vmax=1,s=13,linewidths=0,alpha=.92)
                ax.set_xlim(190,450); ax.set_ylim(130,445)
                ax.add_patch(Rectangle(lo-11,122,122,fill=False,edgecolor='#202020',lw=1.4))
                ax.text(-.13,1.01,label,transform=ax.transAxes,fontsize=28,fontweight='bold')
            else:
                fields=['CoSRu','CoSRv'] if col==1 else ['gradient_u','gradient_v']
                color='#0072B2' if col==1 else '#D55E00'
                vec=sel[fields].to_numpy()@slope_transform
                norm=np.linalg.norm(vec,axis=1); good=norm>0
                vec[good]=10*vec[good]/norm[good,None]; vec[~good]=0
                ax.scatter(sel.px,sel.py,s=13,c=color,zorder=3)
                ax.quiver(sel.px,sel.py,vec[:,0],vec[:,1],angles='xy',scale_units='xy',scale=1,
                          color=color,width=.007,headwidth=4,headlength=5,zorder=4)
                ax.set_xlim(lo[0]-11,hi[0]+11); ax.set_ylim(lo[1]-11,hi[1]+11)
            ax.set_aspect('equal'); ax.axis('off')
        audit['panels'][label]={'module':module,'eligible_n':len(q),'ROI_center_pixels':center.tolist(),
                               'ROI_eligible_n':len(region),'displayed_n':len(sel),'spot_ids':sel['sample'].tolist()}
    cb=fig.colorbar(sc,cax=fig.add_axes([.09,.552,.22,.009]),orientation='horizontal',ticks=[0,.5,1])
    cb.set_label('|cosine|',fontsize=18)
    fig.legend(handles=[Line2D([0],[0],color='#0072B2',lw=2,marker='>',label='CoSR vector'),
                        Line2D([0],[0],color='#D55E00',lw=2,marker='>',label='Expression-gradient vector')],
               loc='center',bbox_to_anchor=(.67,.551),ncol=2,frameon=False,fontsize=17)
    modules=['Oligodendrocyte_myelin','Olfactory_sensory_input','Mitral_tufted_neuron',
             'GABAergic_interneuron','Endothelial_vascular','Astrocyte_glia']
    labels=['Oligodendrocyte/myelin','Olfactory sensory-input','Mitral/tufted-neuron',
            'GABAergic-interneuron','Endothelial/vascular','Astrocyte/glial']
    short=['Oligodendrocyte/\nmyelin','Olfactory\nsensory-input','Mitral/tufted-\nneuron',
           'GABAergic-\ninterneuron','Endothelial/\nvascular','Astrocyte/\nglial']
    colors=['#CC79A7','#0072B2','#009E73','#E69F00','#56B4E9','#A65E2E']
    def clean(ax):
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=14)
    def letter(ax,s):
        ax.text(-.10,1.04,s,transform=ax.transAxes,fontsize=28,fontweight='bold')
    middle=fig.add_gridspec(1,2,left=.075,right=.97,bottom=.337,top=.492,wspace=.22)
    ax=fig.add_subplot(middle[0,0]); clean(ax); letter(ax,'D')
    vals=[d.loc[d.module==m,'abs_cosine_similarity'].dropna().to_numpy() for m in modules]
    bp=ax.boxplot(vals,patch_artist=True,widths=.55,
                  flierprops={'markersize':1.5,'alpha':.25,'marker':'.'},
                  medianprops={'color':'#222222','linewidth':1.4})
    for box,color in zip(bp['boxes'],colors): box.set_facecolor(color); box.set_alpha(.65)
    ax.set_xticks(range(1,7),short,fontsize=11,rotation=20,ha='right')
    ax.set_ylim(-.015,1.02); ax.set_yticks([0,.25,.5,.75,1]); ax.set_ylabel('|cosine|',fontsize=18)
    ax=fig.add_subplot(middle[0,1]); clean(ax); letter(ax,'E')
    cut=pd.read_csv(src/'module_CoSR_gradient_alignment_by_localR2_cutoff.csv')
    for m,color in zip(modules,colors):
        z=cut[cut.module==m].sort_values('localR2_cutoff')
        for _,r in z.iterrows():
            actual=d.loc[(d.module==m)&(d.localR2>=r.localR2_cutoff),'abs_cosine_similarity'].median()
            assert abs(actual-r.median_abs_cosine_similarity)<1e-12
        ax.plot(z.localR2_cutoff,z.median_abs_cosine_similarity,'o-',color=color,lw=2,ms=5)
    ax.set_xticks([.05,.10,.15,.20]); ax.set_xlabel('Local R² cutoff',fontsize=18)
    ax.set_ylabel('Median |cosine|',fontsize=18); ax.set_ylim(.9896,.9982)
    handles=[Line2D([0],[0],color=color,lw=3,label=label) for color,label in zip(colors,labels)]
    fig.legend(handles=handles,loc='center',bbox_to_anchor=(.53,.279),ncol=3,frameon=False,
               fontsize=15,columnspacing=1.5,handlelength=1.5)
    lower=fig.add_gridspec(2,3,left=.075,right=.97,bottom=.052,top=.243,wspace=.22,hspace=.30)
    audit['F']={}
    for i,(m,color) in enumerate(zip(modules,colors)):
        ax=fig.add_subplot(lower[i//3,i%3]); clean(ax)
        if i==0: letter(ax,'F')
        z=d.loc[d.module==m,['gradient_magnitude','CoSR_magnitude']].replace([np.inf,-np.inf],np.nan).dropna()
        x=z.gradient_magnitude.to_numpy(); y=z.CoSR_magnitude.to_numpy()
        X=np.c_[np.ones(len(x)),x]; coef=np.linalg.lstsq(X,y,rcond=None)[0]
        xx=np.linspace(x.min(),x.max(),100); pred=coef[0]+coef[1]*xx
        sigma2=np.sum((y-X@coef)**2)/(len(x)-2)
        se=np.sqrt(sigma2*(1/len(x)+(xx-x.mean())**2/np.sum((x-x.mean())**2)))
        ci=t.ppf(.975,len(x)-2)*se
        ax.scatter(x,y,s=4,color=color,alpha=.35,linewidths=0,rasterized=True)
        ax.fill_between(xx,pred-ci,pred+ci,color=color,alpha=.15)
        ax.plot(xx,pred,color=color,lw=1.8)
        ax.set_xlim(left=min(0,x.min())-.02*max(x.max(),1))
        audit['F'][m]={'n':len(x),'intercept':float(coef[0]),'slope':float(coef[1]),'confidence_band':'OLS mean 95%; not spatially adjusted'}
    fig.text(.017,.158,'CoSR magnitude',rotation=90,va='center',fontsize=18)
    fig.text(.53,.016,'Gradient magnitude of smoothed program score',ha='center',fontsize=18)
    audit['panel_mapping']={'B':'Oligodendrocyte/myelin','C':'Olfactory sensory-input',
                           'D':'All finite absolute cosines','E':'CoSR local R² cutoff sensitivity',
                           'F_order':labels,'original_A':'removed; B–F retained for current discussion'}
    fig.savefig(out/'Figure3_complete.png',dpi=250,facecolor='white')
    fig.savefig(out/'Figure3_complete.pdf',facecolor='white')
    pd.concat(exports).to_csv(out/'displayed_arrow_spots.csv',index=False)
    (out/'render_audit.json').write_text(json.dumps(audit,indent=2))
    print(json.dumps(audit,indent=2))

if __name__=='__main__': main()
