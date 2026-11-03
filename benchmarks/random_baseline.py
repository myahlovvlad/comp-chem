"""Analytic random-ranking baseline on the exact attempted target populations."""
from pathlib import Path
import argparse,csv,json,math
from scipy.stats import hypergeom

def main():
    p=argparse.ArgumentParser();p.add_argument('run',type=Path);a=p.parse_args();summary=json.loads((a.run/'summary.json').read_text(encoding='utf-8'));rows=[]
    for t in summary['targets']:
        n=t['selected_actives']+t['selected_decoys'];na=t['selected_actives'];row=dict(target=t['target'],population=n,actives=na,random_AUC_ROC=.5,random_EF1=1.,random_EF5=1.,model='Uniform random ranking, independent of labels; exact hypergeometric null intervals for EF')
        for fraction,label in [(.01,'EF1'),(.05,'EF5')]:
            count=math.ceil(n*fraction);interval=hypergeom.ppf([.025,.975],n,na,count)*n/(count*na);row[label+'_random_null_95pct']=interval.tolist()
        rows.append(row)
    (a.run/'random_baseline.json').write_text(json.dumps(rows,indent=2),encoding='utf-8');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
