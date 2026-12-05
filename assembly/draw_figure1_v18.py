"""Render the CoSR framework figure. Run with numpy, matplotlib and Pillow."""
from pathlib import Path
from style import PANEL_SIZE, PAGE_WIDTH, configure_type
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle, FancyArrowPatch
from PIL import Image

ROOT = Path(__file__).resolve().parent
ASSETS = ROOT / "assets"
configure_type()
# Coordinates use the original 12-inch canvas. Scale all text to final PDF points.
placement_scale = PAGE_WIDTH / 864
fig = plt.figure(figsize=(12, 8.5), facecolor="white")
ink, accent, gray = "#192d38", "#007f78", "#566b76"

def label(x,y,text,size=9,**options):
    fig.text(x,y,text,fontsize=max(8, min(size, 12)) / placement_scale,va="center",**options)

def axis(x,y,w,h,projection=None):
    return fig.add_axes([x,y,w,h],projection=projection)

def connector(x,y,xx,yy):
    fig.add_artist(FancyArrowPatch((x,y),(xx,yy),transform=fig.transFigure,
                   arrowstyle="-|>",mutation_scale=11,lw=1.2,color="#748790"))

def rule(x,y,x2):
    fig.add_artist(plt.Line2D([x,x2],[y,y],transform=fig.transFigure,
                              lw=.8,color="#bccbd0"))

def spots(ax,xy,values,focus=None,size=45):
    ax.scatter(*xy.T,c=values,s=size,cmap="viridis",norm=score_scale,
               linewidths=.4,edgecolors="white")
    if focus is not None:
        ax.scatter(*xy[focus],s=size*1.65,facecolors="none",edgecolors=ink,lw=1.2)
    ax.set_aspect("equal")
    ax.axis("off")

def result_map(name,box):
    ax=axis(*box)
    ax.imshow(Image.open(ASSETS/(name+".png")),interpolation="nearest")
    ax.axis("off")

def scale(x,y,w,cmap,ticks,limits,labels):
    ax=axis(x,y,w,.009)
    ax.imshow(np.linspace(0,1,256)[None,:],cmap=cmap,aspect="auto",
              extent=[*limits,0,1])
    ax.set_yticks([])
    ax.set_xticks(ticks,labels,fontsize=8/placement_scale)
    ax.tick_params(length=2,pad=2,color=gray)
    for spine in ax.spines.values(): spine.set_visible(False)

# Deterministic synthetic program, shown only in panel A. Each row is a spot.
xy=np.array([(x+.5*(y%2),y*np.sqrt(3)/2) for y in range(-4,5)
             for x in range(-4,5) if x*x+(y*.9)**2<17])
u,v=xy.T
genes=np.column_stack([2+np.tanh(.75*u+.33*v+t)+.12*np.cos(v+t)
                       for t in [-.5,0,.6]])
score=genes.mean(axis=1)
score_scale=Normalize(score.min(),score.max())
focal=np.argmin(np.linalg.norm(xy,axis=1))
distance=np.linalg.norm(xy[:,None,:]-xy[None,:,:],axis=2)
design=np.column_stack([np.ones(len(xy)),xy])
coefs=[]
neighbors=[]
# Toy neighborhoods for illustration. Dataset bandwidth rules are in Methods.
for dist in distance:
    ids=np.argsort(dist,kind="stable")[:19]
    weights=np.exp(-.5*(dist[ids]/dist[ids].max())**2)
    root=np.sqrt(weights)
    coefs.append(np.linalg.lstsq(design[ids]*root[:,None],
                                score[ids]*root,rcond=None)[0])
    neighbors.append(ids)
coefs=np.array(coefs)
vec=coefs[:,1:]
magnitude=np.linalg.norm(vec,axis=1)


from matplotlib.patches import FancyBboxPatch

def frame(x,y,w,h,fill,edge):
    fig.add_artist(FancyBboxPatch((x,y),w,h,transform=fig.transFigure,
                   boxstyle="round,pad=0.004,rounding_size=0.008",
                   facecolor=fill,edgecolor=edge,lw=.8,zorder=-2))

def center(x,y,txt,sz=9,**kw):
    label(x,y,txt,sz,ha="center",**kw)

def pair(x,y,left,right,w,h):
    for j,name in enumerate([left,right]):
        result_map(name,(x+j*w,y,w-.006,h))

def group_label(x,y,name):
    label(x,y-.009,name,9.5)

label(.016,.972,"a",PANEL_SIZE,weight="bold")
frame(.417,.658,.323,.32,"#f3f8f6","#9dbdb3")
for x,t in [(.112,"Gene expression"),(.31,"Program score"),(.578,"Geographically weighted regression")]:
    center(x,.939,t,8.4)
# Inputs: expression values and coordinates refer to the same tissue spots.
rows=np.arange(focal-3,focal+4)
ax=axis(.038,.728,.116,.181)
ax.imshow(genes[rows],cmap="viridis",norm=score_scale,aspect="auto")
ax.set_xticks([]);ax.set_yticks([3],["s"])
ax.set_xlabel("Genes",fontsize=8/placement_scale);ax.set_ylabel("Spots",fontsize=8/placement_scale)
ax.add_patch(Rectangle((-.48,2.51),2.96,.98,fill=False,ec="#e26e22",lw=1.6))
connector(.159,.828,.208,.828)
ax=axis(.208,.70,.180,.228)
spots(ax,xy,score,focal,77)

connector(.382,.825,.416,.825)
ax=axis(.423,.763,.128,.155)
ids=neighbors[focal]
spots(ax,xy[ids],score[ids],int(np.where(ids==focal)[0][0]),80)
center(.484,.745,"Local\nneighborhood",8)
ax=axis(.555,.729,.172,.211,"3d")
xx,yy=np.meshgrid(np.linspace(-2,2,6),np.linspace(-2,2,6))
b,bu,bv=coefs[focal]
ax.plot_surface(xx,yy,b+bu*xx+bv*yy,color="#8dd5c1",alpha=.43,
                edgecolor="#639d96",linewidth=.4,shade=False)
ax.scatter(u[ids],v[ids],score[ids],c=score[ids],cmap="viridis",norm=score_scale,s=14,depthshade=False)
ax.set(xlabel="$u_{\\mathrm{tissue}}$",ylabel="$v_{\\mathrm{tissue}}$",zlabel="S",xticks=[],yticks=[],zticks=[])
for a in (ax.xaxis,ax.yaxis,ax.zaxis): a.labelpad=-10
for axis3d in (ax.xaxis, ax.yaxis, ax.zaxis): axis3d.label.set_size(8/placement_scale)
ax.set_facecolor("#f3f8f6")
ax.view_init(22,-62)
center(.577,.677,r"$S_i=\beta_0(s)+\beta_u(s)u_{\mathrm{tissue},i}+\beta_v(s)v_{\mathrm{tissue},i}+\epsilon_i$",9.5)
connector(.745,.824,.78,.824)
ax=axis(.769,.75,.097,.169)
ax.set(xlim=[-.16,1.2],ylim=[-.13,1.1],aspect="equal")
ax.axis("off"); endpoint=vec[focal]/np.linalg.norm(vec[focal])
ax.plot([0,1.13],[0,0],color=gray,lw=.8);ax.plot([0,0],[0,.96],color=gray,lw=.8)
ax.plot([endpoint[0],endpoint[0],0],[0,endpoint[1],endpoint[1]],ls=":",c=gray)
ax.annotate("",xy=endpoint,xytext=(0,0),arrowprops=dict(arrowstyle="-|>",color=accent,lw=2))
ax.text(.46,-.13,r"$\beta_u$",size=8/placement_scale);ax.text(-.15,.23,r"$\beta_v$",size=8/placement_scale)
center(.810,.726,"CoSR\nvector",8)
ax=axis(.874,.749,.118,.174)
ax.scatter(*xy.T,c=magnitude,cmap="magma",s=45,lw=0)
ax.set_aspect("equal");ax.axis("off")
center(.93,.726,"CoSR\nmagnitude",8)
center(.933,.661,r"$\sqrt{\beta_u^2+\beta_v^2}$",11)

# Panel B uses a single synthetic tissue geometry. Each row is a spot.
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
ygrid,xgrid=np.mgrid[-9:10,-13:14]
xgrid=xgrid+.5*(ygrid%2)
keep=(xgrid/13)**2+(ygrid/8.7)**2+.10*np.sin(.45*xgrid+.18*ygrid)<1
x=xgrid[keep]/10
y=ygrid[keep]/10
dist=np.hypot(x[:,None]-x,y[:,None]-y)
near=np.argsort(dist,axis=1)
local=near[:,:30]
dist_local=np.take_along_axis(dist,local,axis=1)
w=np.exp(-.5*(dist_local/dist_local[:,-1,None])**2)
design=np.column_stack((np.ones(x.size),x,y))
def slopes(z):
    return np.array([np.linalg.lstsq(design[j]*np.sqrt(k[:,None]),z[j]*np.sqrt(k),
                                     rcond=None)[0][1:] for j,k in zip(local,w)])
def length(z):
    return np.linalg.norm(slopes(z),axis=1)
def robust(z):
    return (z-np.median(z))/(1.4826*np.median(abs(z-np.median(z))))
def map_ax(box,z,cmap,norm,size=14):
    ax=axis(*box)
    ax.scatter(x,y,c=z,cmap=cmap,norm=norm,s=size,marker="h",ec="none")
    ax.set(xlim=(-1.4,1.4),ylim=(-.97,.97),aspect="equal")
    ax.axis("off")
    return ax
def bar_key(x0,y0,width,cmap,labels=("Low","High")):
    scale(x0,y0,width,cmap,[0,1],[0,1],labels)
def small_title(x0,y0,txt):
    label(x0,y0,txt,9.4)
def heading(x, y, letter):
    label(x, y, letter, PANEL_SIZE, weight="bold")
heading(.016,.616,"b")
heading(.495,.616,"c")
# Expression-derived mouse domain, independent of CoSR.
mouse=1+.9*np.tanh(4.8*(.54-np.sqrt((x+.12)**2+(1.28*y)**2)))
smoothed=mouse[near[:,:18]].mean(axis=1)
domain=smoothed>=np.quantile(smoothed,.70)
mouse_mag=length(mouse)
ax=map_ax((.000,.357,.28,.194),mouse_mag,"magma",Normalize(0,mouse_mag.max()))
ax.tricontour(x,y,domain.astype(float),levels=[.5],colors=["#00877a"],linewidths=1.8)
bar_key(.298,.462,.134,"magma")
center(.365,.506,"CoSR magnitude",8.1)
fig.add_artist(Line2D([.287,.315],[.357,.357],transform=fig.transFigure,color="#00877a",lw=1.7))
label(.319,.357,"Expression-defined\nboundary",7.4)
steep=2+.7*np.tanh(5*(x-.18*y))
steep+=2-steep.mean()
mag=length(steep)
for cx,field,cmap,name,norm in [
    (.612, steep,"viridis","ECM program score",Normalize(steep.min(),steep.max())),
    (.865, mag,"magma","CoSR magnitude",Normalize(0,mag.max()))]:
    center(cx,.55,name,8.1)
    map_ax((cx-.107,.354,.214,.177),field,cmap,norm)
    bar_key(cx-.073,.331,.146,cmap)
connector(.714,.443,.758,.443)
heading(.016,.269,"d")
heading(.495,.269,"e")
others=[2+np.tanh(3.4*(x-.22*y+offset)) for offset in [-.20,-.10,0,.10,.20]]
template=np.median([robust(length(f)/f.std()) for f in others],axis=0)
epi=others[2]+1.6*np.exp(-((x-.64)**2/.07+(y+.31)**2/.06))
obs=robust(length(epi)/epi.std())
predictors=np.column_stack((np.ones(len(x)),template,x,y,x*x,y*y,x*y))
fit=predictors@np.linalg.lstsq(predictors,obs,rcond=None)[0]
res=obs-fit
# Parallel views of the shared pattern and target residual; neither panel is a fitted value.
limit=max(np.max(abs(template)),np.max(abs(res)))
norm=TwoSlopeNorm(0,-limit,limit)
for xx,z,name in [(.033,template,"Shared template"),
                  (.249,res,"Epithelial-specific\nCoSR residual")]:
    center(xx+.105,.221,name,7.8)
    map_ax((xx,.056,.210,.154),z,"PuOr_r",norm,size=25)
scale(.143,.037,.193,"PuOr_r",[0,.5,1],[0,1],["−","0","+"])
# Local coupling is a separate regression. Illustrative masks use upper quartiles.
ecm=steep+.15*np.sin(6*y)
sen=(.20+.80/(1+np.exp(-5*(y+.12))))*(ecm-ecm.mean())+.12*np.sin(2*x+y)
ez=(ecm-ecm.mean())/ecm.std(); sz=(sen-sen.mean())/sen.std()
coupling=np.array([np.linalg.lstsq(np.column_stack((np.ones(len(j)),ez[j]))*np.sqrt(k[:,None]),
                         sz[j]*np.sqrt(k),rcond=None)[0][1] for j,k in zip(local,w)])
cm=coupling>=np.quantile(coupling,.75)
m=length(ecm);em=m>=np.quantile(m,.75)
def activity(box,ec,cc):
    ax=axis(*box)
    ax.scatter(x,y,c=np.where(ec,"#eb9c39","#e4e9eb"),s=20,marker="h",ec="none")
    if cc is not None:
        mask=np.zeros_like(xgrid,dtype=float);mask[keep]=cc
        ax.contour(xgrid/10,ygrid/10,mask,levels=[.5],colors=["#007c71"],linewidths=1.6)
    ax.set(xlim=(-1.4,1.4),ylim=(-.97,.97),aspect="equal");ax.axis("off")
for j,t in enumerate(["ECM","Coupling","Spatial overlap"]):
    xx=.492+.169*j
    center(xx+.075,.221,t,8.6)
    activity((xx,.056,.150,.154), em if j!=1 else np.zeros_like(em), cm if j else None)
center(.6515,.133,"+",13);connector(.807,.133,.834,.133)
label(.538,.039,"●",9,color="#eb9c39");label(.554,.039,"ECM-active",8)
fig.add_artist(Line2D([.724,.751],[.039,.039],transform=fig.transFigure,color="#007c71",lw=1.7))
label(.760,.039,"Coupling-active",8)
# Set the s tick and the formula symbol labels at the same final reading size.
for axes in fig.axes:
    axes.tick_params(labelsize=8 / placement_scale)
# The exported page has the manuscript width, so figure type is measurable at 100%.
from io import BytesIO
import pymupdf
buffer = BytesIO()
fig.savefig(buffer, format="pdf", facecolor="white")
with pymupdf.open(stream=buffer.getvalue(), filetype="pdf") as source, pymupdf.open() as out:
    page = out.new_page(width=PAGE_WIDTH, height=PAGE_WIDTH * 8.5 / 12)
    page.show_pdf_page(page.rect, source, 0)
    out.save(ROOT.parent / "figures/main/Figure1.pdf", deflate=True)


