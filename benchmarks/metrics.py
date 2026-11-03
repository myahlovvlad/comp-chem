"""Receptor-frame RMSD and statistically tie-aware screening metrics."""
import math
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

def rmsd(reference,predicted):
    a=Chem.RemoveAllHs(Chem.Mol(reference));b=Chem.RemoveAllHs(Chem.Mol(predicted))
    if a.GetNumAtoms()!=b.GetNumAtoms():raise ValueError('Heavy-atom count differs')
    # CalcRMS does not align; AlignMol/GetBestRMS would hide docking errors.
    return float(rdMolAlign.CalcRMS(b,a,maxMatches=10000,symmetrizeConjugatedTerminalGroups=True))

def topk(values,k):
    finite=[v for v in values[:k] if v is not None and math.isfinite(v)]
    return min(finite) if finite else None

def roc_auc(labels,scores):
    if len(labels)!=len(scores) or not labels:raise ValueError('Invalid labels/scores')
    if any(y not in (0,1) for y in labels) or any(math.isnan(s) for s in scores):raise ValueError('Invalid ranking')
    pos=sum(labels);neg=len(labels)-pos
    if not pos or not neg:return None
    pairs=sorted(zip(scores,labels));better=0.;neg_after=neg;i=0
    while i<len(pairs):
        j=i+1
        while j<len(pairs) and pairs[j][0]==pairs[i][0]:j+=1
        p=sum(y for _,y in pairs[i:j]);n=j-i-p;neg_after-=n;better+=p*(neg_after+0.5*n);i=j
    return better/(pos*neg)

def enrichment(labels,scores,fraction):
    if not 0<fraction<=1 or not labels or len(labels)!=len(scores):raise ValueError('Invalid enrichment inputs')
    if any(y not in (0,1) for y in labels) or any(math.isnan(s) for s in scores):raise ValueError('Invalid ranking')
    active=sum(labels)
    if not active:return None
    k=max(1,math.ceil(len(labels)*fraction));pairs=sorted(zip(scores,labels));hits=0.;i=0
    while i<min(k,len(pairs)):
        j=i+1
        while j<len(pairs) and pairs[j][0]==pairs[i][0]:j+=1
        selected=min(k,j)-i;hits+=sum(y for _,y in pairs[i:j])*selected/(j-i);i=j
    return (hits/k)/(active/len(labels))
