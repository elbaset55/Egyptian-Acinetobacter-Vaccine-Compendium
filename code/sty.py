import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.text as mt
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.titlesize':8.5,
  'axes.linewidth':0.8,'xtick.major.width':0.8,'ytick.major.width':0.8,'xtick.major.size':3,'ytick.major.size':3,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#2c3c56'})
W=7.087   # 180 mm
INK='#0f294a'; BLUE='#1d4ed8'; TEAL='#0d9488'; NAVY='#1e3a8a'; SLATE='#64748b'; ORANGE='#d97706'; PURPLE='#6d28d9'; AMBER='#fbbf24'; SKY='#e7f1fe'
def fonts(fig):
    return sorted({round(t.get_fontsize(),2) for t in fig.findobj(mt.Text) if t.get_text().strip() and t.get_visible()})
def small(fig,minpt=8.0):
    return [(t.get_text()[:40],t.get_fontsize()) for t in fig.findobj(mt.Text) if t.get_text().strip() and t.get_visible() and t.get_fontsize()<minpt-1e-6]
def save(fig,name,dpi=600,outdir='figF'):
    import os; os.makedirs(outdir,exist_ok=True)
    s=small(fig); assert not s,('text <8pt',s)
    fig.savefig(f'{outdir}/{name}.png',dpi=dpi); plt.close(fig)
    im=Image.open(f'{outdir}/{name}.png').convert('RGB'); im.save(f'{outdir}/{name}.tif',compression='tiff_lzw',dpi=(dpi,dpi)); im.save(f'{outdir}/{name}.png',dpi=(dpi,dpi))
    return im.size
def preview(name,outdir='figF',w=1500):
    im=Image.open(f'{outdir}/{name}.png').convert('RGB'); r=w/im.size[0]; im.resize((w,int(im.size[1]*r)),Image.LANCZOS).save(f'{outdir}/pv_{name}.png')
