"""在课设目录中执行 python measure.py，读取六个 CIF，重算距离、键角、相对偏差并重绘图 3。
需要 NumPy、ASE 和 Matplotlib。所有几何量都由随附文件直接计算。
"""
from pathlib import Path
from itertools import combinations
import csv
import numpy as np
from ase.io import read
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
STATES = ['R','I','P1']
PAIRS = [(96,97),(1,96),(14,97),(96,99),(97,99),(97,102)]
LABELS = ['Fe'+str(i) for i in range(1,40)] + ['O'+str(i) for i in range(40,99)] + ['H'+str(i) for i in range(99,103)]
NAVY, RED, TEAL, GOLD = '#234D70', '#B74132', '#00766E', '#995718'
plt.rcParams.update({'pdf.fonttype':42, 'font.size':9, 'text.color':NAVY, 'axes.labelcolor':NAVY,
                     'xtick.color':NAVY, 'ytick.color':NAVY, 'axes.spines.right':False,
                     'axes.spines.top':False, 'axes.edgecolor':'#8095A5', 'axes.linewidth':.7})


def load(method, state):
    path = BASE/'data'/f'{method}_{state}.cif'
    labels = [s.split()[0] for s in path.read_text().split('_atom_site_occupancy')[1].splitlines() if s.strip()]
    assert labels == LABELS
    atoms = read(path)
    assert len(atoms)==102 and atoms.cell.orthorhombic
    assert [f'{a.symbol}{a.index+1}' for a in atoms] == labels
    return atoms


def vector(atoms, origin, target):
    return atoms.get_distance(origin-1, target-1, vector=True, mic=True)


def angle(atoms, i, j, k):
    return atoms.get_angle(i-1, j-1, k-1, mic=True)


def distance(atoms, i, j):
    return np.linalg.norm(vector(atoms,i,j))


def write_csv(name, header, rows):
    with (BASE/'data'/name).open('w', encoding='utf-8-sig', newline='') as f:
        out = csv.writer(f)
        out.writerow(header)
        out.writerows(rows)


def measure(structures):
    comparisons, sites, angles = [], [], []
    for state in STATES:
        ref, calc = structures['VASP',state], structures['CP2K',state]
        for i,j in PAIRS:
            expected, observed = [distance(atoms,i,j) for atoms in (ref,calc)]
            deviation = 100*abs(observed-expected)/expected
            comparisons.append([state,LABELS[i-1]+'–'+LABELS[j-1],expected,observed,deviation])
        for method in ('VASP','CP2K'):
            a = structures[method,state]
            for fe in [1,14]:
                nearest = sorted((distance(a,fe,o),o) for o in range(40,99))
                for rank,(length,oxygen) in enumerate(nearest[:7],1):
                    sites.append([method,state,fe,rank,oxygen,length,int(length<=2.50)])
                if fe==1:
                    shell = [o for d,o in nearest if d<=2.50]
                    ranked = sorted([(angle(a,i,1,k),i,k) for i,k in combinations(shell,2)], reverse=True)
                    for degrees,i,k in ranked:
                        angles.append([method,state,LABELS[i-1]+'–Fe1–'+LABELS[k-1],degrees])
                    print(method,state,'Fe1 shell',shell,'outer/next',round(nearest[len(shell)-1][0],5),round(nearest[len(shell)][0],5))
                    if len(shell)==5:
                        print('tau5 =',(ranked[0][0]-ranked[1][0])/60)
                    print('trans pairs:',ranked[:len(shell)//2])
            angles.append([method,state,'O96–H99–O97',angle(a,96,99,97)])
    write_csv('distances.csv',['构型','原子对','VASP_Å','CP2K_Å','绝对相对偏差_%'],comparisons)
    write_csv('neighbours.csv',['来源','构型','Fe编号','距离次序','O编号','距离_Å','2.50Å内'],sites)
    write_csv('angles.csv',['来源','构型','角的三个原子','角度_°'],angles)
    errors = [row[-1] for row in comparisons]
    print('Mean and maximum absolute relative deviations (%)',np.mean(errors),max(errors))
    for state,pair,ref,value,err in comparisons:
        print(f'{state} {pair} {ref:.4f} {value:.4f} {err:.2f}%')


def draw_changes(structures):
    fig, axes=plt.subplots(1,2,figsize=(6.45,2.12),gridspec_kw={'wspace':.32})
    for panel,ax in enumerate(axes):
        pairs = PAIRS[:3] if panel==0 else PAIRS[3:5]
        colors = [RED,NAVY,TEAL] if panel==0 else [GOLD,TEAL]
        for pos,((i,j),color) in enumerate(zip(pairs,colors)):
            vals = [distance(structures['CP2K',k],i,j) for k in STATES]
            x = np.arange(3)+.235*(pos-(len(pairs)-1)/2)
            ax.bar(x,vals,width=.21,color=color,label=LABELS[i-1]+'–'+LABELS[j-1])
        ax.set(xticks=range(3),xticklabels=STATES,ylabel='d  (Å)',ylim=(0,4.25 if panel==0 else 2.4))
        ax.set_yticks([0,1,2,3] if panel==0 else [0,.5,1,1.5,2])
        ax.grid(axis='y',color='#D1DDE5',lw=.55)
        ax.set_axisbelow(True)
        ax.legend(loc='upper center',ncol=len(pairs),frameon=False,handlelength=.8,columnspacing=.8,handletextpad=.3,fontsize=7.1)
    fig.savefig(BASE/'figures'/'distances.pdf',bbox_inches='tight',pad_inches=.04)
    plt.close(fig)


if __name__=='__main__':
    structures={(method,state):load(method,state) for method in ['VASP','CP2K'] for state in STATES}
    measure(structures)
    draw_changes(structures)
