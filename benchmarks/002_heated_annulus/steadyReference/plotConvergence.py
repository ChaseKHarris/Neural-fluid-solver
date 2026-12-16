"""Plot independent cross-lines from saved measured steady annulus results."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
H=Path(__file__).resolve().parent
def plot():
    rows=json.loads((H/'results.json').read_text())
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for column,(vary,fixed,value) in enumerate([('nr','nz',256),('nz','nr',128)]):
        s=sorted([r for r in rows if r[fixed]==value],key=lambda r:r[vary])
        x=[r[vary] for r in s]
        ax[0,column].semilogx(x,[r['peakWallRise_K'] for r in s],'o-')
        ax[0,column].set(xlabel=vary,ylabel='Peak wall rise (K)',title=f'{fixed} = {value}',xticks=x);ax[0,column].ticklabel_format(axis='y',style='plain',useOffset=False)
        ax[1,column].loglog(x,[100*r['gradientRelativeL2'] for r in s],'o-',label='Recovered wall gradient L2')
        ax[1,column].loglog(x,[100*r['energyError'] for r in s],'s-',label='Physical energy imbalance')
        ax[1,column].set(xlabel=vary,ylabel='Relative error (%)',xticks=x);ax[1,column].legend()
    fig.savefig(H/'independent_convergence.png',dpi=150)
if __name__=='__main__':plot()
