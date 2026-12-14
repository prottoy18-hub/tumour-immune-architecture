"""Plot dimensions, typography and export settings."""
import os
import matplotlib as mpl
from matplotlib import font_manager
import matplotlib.pyplot as plt

MM = 1 / 25.4
BLUE, ORANGE, GREEN, PURPLE, GREY, INK = '#0072B2', '#D55E00', '#009E73', '#6A3D9A', '#7A7A7A', '#111111'

def configure():
    requested = os.environ.get('SPATIAL_FIGURE_FONT')
    for family in ([requested] if requested else ['Arial','Helvetica','Liberation Sans','DejaVu Sans']):
        try:
            for weight in ('normal','bold'):
                p=font_manager.findfont(font_manager.FontProperties(family=family,weight=weight),fallback_to_default=False)
                if font_manager.FontProperties(fname=p).get_name().casefold()!=family.casefold(): raise ValueError(family)
            break
        except ValueError:
            continue
    else: raise RuntimeError('Requested figure font unavailable')
    mpl.rcParams.update({'font.family':family,'font.size':6.5,'axes.labelsize':7,'axes.labelweight':'bold','axes.titlesize':7,'axes.titleweight':'bold','xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6,'axes.linewidth':.8,'axes.spines.top':True,'axes.spines.right':True,'axes.edgecolor':INK,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':3,'lines.linewidth':1.1,'lines.markersize':3.6,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.dpi':600,'figure.dpi':150,'axes.grid':False})
    return family

def figure(w,h): return plt.figure(figsize=(w*MM,h*MM),facecolor='white')
def axis(fig,x,y,w,h):
    W,H=fig.get_size_inches()/MM
    return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def letter(fig,x,y,label):
    W,H=fig.get_size_inches()/MM
    fig.text(x/W,1-y/H,label,fontsize=8,fontweight='bold',ha='left',va='top')
def save(fig,dest,name):
    # Keep the exact millimetre canvas rather than recropping exports.
    for ext in ('pdf','svg','png'):
        fig.savefig(dest/f'{name}.{ext}',dpi=600,facecolor='white')
    plt.close(fig)
