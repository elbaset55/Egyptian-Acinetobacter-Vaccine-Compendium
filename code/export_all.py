import sys, importlib, os
from sty import save, small, fonts
OUT='Figures_final'; os.makedirs(OUT,exist_ok=True)
def get(mod,fn,*a):
    m=importlib.import_module(mod); r=getattr(m,fn)(*a); return r[0] if isinstance(r,tuple) else r
jobs=[(1,'fF1','fig1',(True,)),(2,'fF2','fig2',(True,)),(3,'fF3','fig3',(True,)),(4,'fF4','fig4',(True,)),(5,'fF5','fig5',(True,)),(6,'fF6','fig6',(True,)),(7,'fF7','fig7',()),(8,'fF8','fig8',()),(9,'fF9','fig9',())]
for n,mod,fn,a in jobs:
    f=get(mod,fn,*a); print(n,fonts(f),f.get_size_inches().round(3),save(f,f'Figure_{n}',dpi=600,outdir=OUT))
