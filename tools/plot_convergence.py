"""Export standard Matplotlib histograms from recorded redocking minimizations."""
from pathlib import Path
import argparse,csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def main():
    p=argparse.ArgumentParser();p.add_argument('diagnostics',type=Path);a=p.parse_args();rows=list(csv.DictReader((a.diagnostics/'convergence_report.csv').open(encoding='utf-8')))
    gradients=np.array([float(r['final_gradient_rms']) for r in rows if r['final_gradient_rms']]);iterations=np.array([int(r['iterations']) for r in rows if r['iterations']]);positive=gradients[gradients>0]
    if not len(positive):raise SystemExit('No positive measured gradients; cannot plot fabricated values')
    bins=np.geomspace(positive.min()*.9,positive.max()*1.1,25);counts,edges=np.histogram(positive,bins)
    with (a.diagnostics/'final-gradient-histogram.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['rms_gradient_lower','rms_gradient_upper','count']);w.writerows(zip(edges[:-1],edges[1:],counts))
    fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained');ax.hist(positive,bins=bins,color='#246b8e',edgecolor='white');ax.set(xscale='log',xlabel='Final RMS gradient (kcal/mol/Angstrom)',ylabel='Recorded minimizations',title='Native UFF v1: all redocking minimizations');ax.grid(axis='y',alpha=.2)
    fig.savefig(a.diagnostics/'final-gradient.png',dpi=180);fig.savefig(a.diagnostics/'final-gradient.svg');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained');ax.hist(iterations,bins=25,color='#449d76',edgecolor='white');ax.set(xlabel='Accepted minimizer iterations',ylabel='Recorded minimizations',title='Native UFF v1: convergence and exhausted limits');ax.grid(axis='y',alpha=.2);fig.savefig(a.diagnostics/'iterations.png',dpi=180);plt.close(fig)
    (a.diagnostics/'plot-manifest.json').write_text(json.dumps(dict(matplotlib=matplotlib.__version__,numpy=np.__version__,measured_gradients=len(gradients),zero_gradients=int(sum(gradients==0)),unknown_gradients=len(rows)-len(gradients),source='convergence_report.csv',definition='RMS over all Cartesian gradient components; all statuses included'),indent=2),encoding='utf-8')
if __name__=='__main__':main()
