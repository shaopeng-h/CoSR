"""Render saved Figure 6 results only. python build_figure6_complete.py --input-dir inputs --out-dir panels"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
import pyreadr
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import Normalize

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input-dir',type=Path,default=Path(__file__).resolve().parents[1]/'source_data');p.add_argument('--out-dir',type=Path,default=Path(__file__).parent/'panels');a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
 sample = 'V10T03-281-C1'
 folder = Path('lung_sections') / sample
 names=['real_program_empirical_null_results.csv','Fig6C_reconstructed_source_values.csv','biological_unit_HC95_spatial_overlap.csv','HC_reference_coupling_beta_thresholds.csv','biological_unit_continuous_and_HC_referenced_coupling.csv']
 names.extend([(folder / f'{sample}_coupling_and_CoSR_spot_metrics.rds').as_posix(), (folder / 'tissue_lowres_image.png').as_posix()])
 b,c,e,th,d=[pd.read_csv(a.input_dir/n) for n in names[:5]]
 s=next(iter(pyreadr.read_r(str(a.input_dir/names[5])).values()));assert set(s.sample_safe)=={'V10T03-281-C1'}
 names.extend((folder / name).as_posix() for name in ('scalefactors_json.json', 'tissue_positions_list.csv'))
 scales=json.loads((a.input_dir/names[7]).read_text());pos=pd.read_csv(a.input_dir/names[8],header=None,names=['barcode','in_tissue','array_row','array_col','full_y','full_x'])
 check=s.merge(pos,on='barcode',suffixes=('','_pos'),validate='one_to_one');assert len(check)==len(s)
 for axis in ['x','y']:np.testing.assert_allclose(check['pixel_'+axis+'_lowres'],check['full_'+axis]*scales['tissue_lowres_scalef'],atol=1e-6,rtol=0)
 t=float(th.loc[np.isclose(th.hc_quantile,.95),'threshold_value'].iloc[0]);eligible=s.component_eligible.eq(True)
 reliable=eligible & np.isfinite(s.coupling_beta_ECM)&np.isfinite(s.coupling_localR2)&(s.coupling_localR2>=.1)
 ca=reliable&(s.coupling_beta_ECM>t);ea=eligible&s.ECM_CoSR_active.eq(True)
 states=[eligible&~ca&~ea,ca&~ea,ea&~ca,ca&ea];counts=np.array([x.sum() for x in states]);assert counts.sum()==eligible.sum()
 assert np.array_equal(ca.to_numpy(),(states[1]|states[3]).to_numpy());assert np.array_equal(ea.to_numpy(),(states[2]|states[3]).to_numpy())
 order=['ECM','Myofibroblast','Epithelial_stress','SenMayo'];labs=['ECM','Myofibroblast','Epithelial\nstress','Senescence-\nassociated']
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.spines.top':False,'axes.spines.right':False})
 fig=plt.figure(figsize=(18,19),facecolor='white')
 def label(x,y,v):fig.text(x,y,v,fontsize=25,weight='bold')
 label(.025,.969,'B');label(.54,.969,'C')
 bx=fig.add_axes([.075,.765,.395,.185]);xx=np.arange(4)
 stat=['IPF_minus_HC_q90_CoSR','IPF_minus_HC_residual_q90'];bc=['#169c9b','#7c4dab']
 for j,k in enumerate(stat):
  vals=b[b.statistic.eq(k)].set_index('program').loc[order,'empirical_percentile'].to_numpy();bx.bar(xx+(j-.5)*.34,vals,.32,color=bc[j])
  for x,v in zip(xx+(j-.5)*.34,vals):bx.text(x,v+.022,f'{v:.2f}',ha='center',fontsize=13)
 bx.axhline(.95,color='#718096',ls='--',lw=1.4);bx.set_ylim(0,1.11);bx.set_yticks([0,.5,.95,1]);bx.set_xticks(xx,labs);bx.set_ylabel('Matched-null empirical percentile',fontsize=14)
 bx.legend([Patch(color=k) for k in bc],['IPF–HC q90 normalized CoSR magnitude shift','IPF–HC q90 program-specific CoSR residual shift'],loc='upper left',bbox_to_anchor=(-.03,-.20),frameon=False,fontsize=11.5)
 cx=fig.add_axes([.615,.765,.35,.185]);cl=['#159d9a','#3b6fb6','#7c4dab','#d95f70']
 for k,l,col in zip(order,labs,cl):
  r=c[c.program.eq(k)].iloc[0];v=b[b.program.eq(k)&b.statistic.eq(stat[1])].real_value.iloc[0];np.testing.assert_allclose(r.residual_raw,v)
  cx.scatter(r.shared_raw,r.residual_raw,s=120,color=col);cx.annotate(l.replace('\n',' '),(r.shared_raw,r.residual_raw),xytext=(8,0),textcoords='offset points',fontsize=12,va='center')
 cx.set_xlim(.3,1.13);cx.set_ylim(-.01,.53);cx.set_xticks([.4,.6,.8,1]);cx.axhline(0,color='#aaa',lw=1)
 cx.set_xlabel('Shared-template correlation\n(IPF median Spearman correlation)',fontsize=12)
 cx.set_ylabel('IPF–HC q90 program-specific\nCoSR residual shift',fontsize=12)
 label(.025,.666,'D');label(.66,.666,'E')
 ds=[]
 for j,(field,title) in enumerate([('median_coupling_beta','Median coupling coefficient'),('q90_coupling_beta','q90 coupling coefficient'),('fraction_coupling_HC95','HC95 coupling-active fraction')]):
  ax=fig.add_axes([.06+j*.197,.476,.161,.155]);med=[];lo=[];hi=[]
  for fs in range(4):
   v=d.loc[d.FS.eq(fs),field].dropna().to_numpy();q=np.quantile(v,[.25,.5,.75]);lo.append(q[0]);med.append(q[1]);hi.append(q[2]);ax.scatter(fs+np.linspace(-.065,.065,len(v)),v,s=27,facecolors='none',edgecolors='#7c8794');ds.append({'metric':field,'FS':fs,'q25':q[0],'median':q[1],'q75':q[2]})
  ax.errorbar(range(4),med,yerr=[np.array(med)-lo,np.array(hi)-med],color='#117d76',marker='o',capsize=3,lw=2);ax.set_xticks(range(4),['FS0','FS1','FS2','FS3']);ax.set_title(title,fontsize=11.5,pad=12);ax.tick_params(labelsize=11)
  if j==2:ax.set_ylim(-.035,1)
 fig.text(.35,.442,'Fibrosis score (FS)',ha='center',fontsize=14)
 fig.text(.35,.651,'Local senescence–ECM coupling',ha='center',fontsize=14)
 ex=fig.add_axes([.80,.476,.17,.155]);es=[]
 comps=['HC95_coupling_vs_ECM_CoSR','HC95_coupling_vs_Epithelial_specific','ECM_CoSR_vs_Epithelial_specific']
 el=['HC95 coupling-active\nvs ECM HC95-active','HC95 coupling-active\nvs epithelial-residual\nHC95-active','ECM HC95-active\nvs epithelial-residual\nHC95-active']
 for j,(comp,col) in enumerate(zip(comps,['#169c9b','#7c4dab','#ed8b31'])):
  v=e.loc[e.condition.str.lower().eq('ipf')&e.comparison.eq(comp),'jaccard'].dropna();q=np.quantile(v,[.25,.5,.75]);ex.barh(j,q[1],height=.48,color=col);ex.plot(q[[0,2]],[j,j],color='#25313d',lw=1.6);ex.scatter(q[1],j,color='white',edgecolor='#25313d',zorder=3);ex.text(q[1]+.012,j-.20,f'{q[1]:.2f}',fontsize=11);es.append({'comparison':comp,'q25':q[0],'median':q[1],'q75':q[2]})
 ex.set_yticks(range(3),el,fontsize=10);ex.invert_yaxis();ex.set_xlim(0,.55);ex.set_xlabel('Jaccard index',fontsize=13)
 # Shared full-image bounds and equal physical axis boxes; legends outside maps.
 im=Image.open(a.input_dir/names[6]).convert('RGB');w,h=im.size
 palette=['#aeb5bd','#009e95','#e67e22','#6a51a3'];mapaxes=[]
 for x,L,title in zip([.025,.35,.675],['F','G','H'],['Local senescence–ECM coupling','ECM HC95-active spots','Four-state decomposition']):
  label(x,.407,L);fig.text(x+.155,.41,title,ha='center',fontsize=13)
  ax=fig.add_axes([x,.095,.31,.30]);ax.imshow(im,extent=(0,w,h,0),origin='upper',alpha=.22);ax.scatter(s.loc[eligible,'pixel_x_lowres'],s.loc[eligible,'pixel_y_lowres'],s=(4 if L=='H' else 2),color=palette[0],alpha=(.85 if L=='H' else .35),linewidths=0);ax.set(xlim=(0,w),ylim=(h,0));ax.set_aspect('equal');ax.axis('off');mapaxes.append(ax)
 v=s.loc[reliable,'coupling_beta_ECM'];sc=mapaxes[0].scatter(s.loc[reliable,'pixel_x_lowres'],s.loc[reliable,'pixel_y_lowres'],c=v,cmap='cividis',norm=Normalize(v.min(),v.max()),s=6,linewidths=0)
 for mask,col in [(ea,palette[2])]:mapaxes[1].scatter(s.loc[mask,'pixel_x_lowres'],s.loc[mask,'pixel_y_lowres'],s=7,color=col,linewidths=0)
 for mask,col in zip(states[1:],palette[1:]):mapaxes[2].scatter(s.loc[mask,'pixel_x_lowres'],s.loc[mask,'pixel_y_lowres'],s=7,color=col,linewidths=0)
 cbax=fig.add_axes([.055,.076,.25,.011]);cb=fig.colorbar(sc,cax=cbax,orientation='horizontal');cb.ax.tick_params(labelsize=10);cb.set_label(f'Local senescence–ECM coupling coefficient\nHC95 coupling threshold = {t:.4f}',fontsize=10)
 cb.ax.axvline(t,color='white',lw=2);cb.ax.axvline(t,color='black',lw=.7)
 fig.text(.507,.103,f'ECM HC95-active fraction: {ea.sum()/eligible.sum():.1%}',ha='center',fontsize=11,color=palette[2])
 fig.text(.83,.103,'TD032A · FS2 · V10T03-281-C1',ha='center',fontsize=11)
 ix=fig.add_axes([.37,.068,.59,.025]);start=0
 for count,col in zip(counts,palette):
  f=count/counts.sum();ix.barh(0,f,left=start,color=col,height=.75);ix.text(start+f/2,0,f'{f:.1%}',ha='center',va='center',fontsize=13,color='white' if col==palette[3] else '#202c36');start+=f
 ix.set_xlim(0,1);ix.set_ylim(-.5,.5);ix.axis('off')
 fig.legend([Patch(color=k) for k in palette],['Neither','HC95 coupling-active only','ECM HC95-active only','Both'],loc='lower center',bbox_to_anchor=(.665,.018),ncol=2,frameon=False,fontsize=12)
 # Enlarge text while keeping all axes and figure geometry fixed.
 from matplotlib.text import Text
 for text in fig.findobj(match=Text):
  if not text.get_text():continue
  size=text.get_fontsize()
  text.set_fontsize(size*(1.16 if size>=20 else 1.22))
 # Long labels use line breaks within their existing areas.
 for text in fig.findobj(match=Text):
  value=text.get_text()
  if value=='HC95 coupling-active fraction':text.set_text('HC95 coupling-active\nfraction');text.set_fontsize(13)
  if value=='Local senescence–ECM coupling coefficient\nHC95 coupling threshold = '+f'{t:.4f}':text.set_fontsize(11.2)
  if value=='TD032A · FS2 · V10T03-281-C1':text.set_fontsize(12)
  if value.startswith('ECM HC95-active fraction:'):text.set_fontsize(12)
 fig.canvas.draw();bounds=[ax.get_position().bounds for ax in mapaxes];np.testing.assert_allclose([v[2:] for v in bounds],np.tile(bounds[0][2:],(3,1)))
 for f,dpi in [('Figure6_redrawn.png',260),('Figure6_preview.png',90)]:fig.savefig(a.out_dir/f,dpi=dpi)
 plt.close(fig)
 report={'threshold':t,'eligible':int(eligible.sum()),'coupling_reliable':int(reliable.sum()),'coupling_active':int(ca.sum()),'ECM_active':int(ea.sum()),'state_counts':counts.tolist(),'state_fractions':(counts/counts.sum()).tolist(),'D':ds,'E':es,'map_bounds':bounds,'inputs':{n:hashlib.sha256((a.input_dir/n).read_bytes()).hexdigest() for n in names},'changes':'Render only. No refitting. B–H labels retained; former I integrated below G/H. F continuous cividis with HC95 tick; H and integrated composition bar share palette; visible gray neither spots; enlarged map axes. Full H&E extent for F/G/H.'}
 (a.out_dir/'Figure6_audit.json').write_text(json.dumps(report,indent=2))
 print(json.dumps({k:report[k] for k in ['threshold','eligible','coupling_active','ECM_active','state_counts','state_fractions']}))
if __name__=='__main__':main()
