"""Recompute Vina context from the published authors' public data, not native input.

HTTP ranges read only five target files from the 8.57 GB ZIP. Selected members
are CRC-checked and SHA256-recorded; the advertised whole-ZIP MD5 is NOT claimed
as verified without downloading the entire archive. Pickles are never loaded.
"""
from pathlib import Path
import io,json,urllib.request,zipfile,hashlib,re,argparse,collections,csv
import pandas as pd
from rdkit import Chem,RDLogger
from rdkit.ML.Scoring import Scoring
from benchmarks.metrics import roc_auc,enrichment
ROOT=Path(__file__).resolve().parents[1]
URL='https://zenodo.org/records/14905986/files/data.zip?download=1'
SIZE=8572145408
TARGETS=['AA2AR','ABL1','ACES','ADA','ADRB2']

class RemoteZip(io.RawIOBase):
    def __init__(self):self.pos=0;self.blocks=collections.OrderedDict();self.downloaded=0
    def seek(self,offset,whence=0):
        self.pos=offset if whence==0 else self.pos+offset if whence==1 else SIZE+offset
        if self.pos<0 or self.pos>SIZE:raise ValueError('Invalid remote ZIP seek')
        return self.pos
    def tell(self):return self.pos
    def read(self,n=-1):
        if n<0:n=SIZE-self.pos
        n=min(n,SIZE-self.pos)
        if n>16*1024*1024:raise ValueError('Unbounded remote read refused')
        data=[];block_size=4*1024*1024
        while n>0:
            start=self.pos//block_size*block_size;end=min(start+block_size,SIZE)-1
            if start not in self.blocks:
                if self.downloaded+end-start+1>512*1024*1024:raise ValueError('Literature download budget exceeded')
                request=urllib.request.Request(URL,headers={'Range':f'bytes={start}-{end}'})
                with urllib.request.urlopen(request,timeout=60) as r:
                    if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{end}/{SIZE}':raise ValueError('Server did not honor exact HTTP range')
                    chunk=r.read(end-start+1)
                if len(chunk)!=end-start+1:raise ValueError('Truncated range response')
                self.blocks[start]=chunk;self.downloaded+=len(chunk)
                if len(self.blocks)>8:self.blocks.popitem(last=False)
            chunk=self.blocks[start];count=min(n,len(chunk)-(self.pos-start));data.append(chunk[self.pos-start:self.pos-start+count]);self.pos+=count;n-=count
        return b''.join(data)

def member(z,name,path):
    info=z.getinfo(name)
    if info.file_size>700*1024*1024:raise ValueError('Literature member exceeds size budget')
    path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_name(path.name+'.partial');h=hashlib.sha256();count=0
    with z.open(info) as src,temp.open('wb') as dest:
        while chunk:=src.read(1024*1024):h.update(chunk);count+=len(chunk);dest.write(chunk)
    assert count==info.file_size;temp.replace(path)
    return dict(member=name,size=count,zip_crc32=f'{info.CRC:08x}',sha256=h.hexdigest())

def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=ROOT/'target/literature-vina-dudez');p.add_argument('--out',type=Path,default=ROOT/'benchmarks/results/literature-vina-dudez.json');a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True);raw=RemoteZip();results=[];sources=[];RDLogger.DisableLog('rdApp.warning')
    with zipfile.ZipFile(raw) as z:
        for target in TARGETS:
            labels={};label_sources=[]
            for label,file in [(1,'ligands.teb.smi'),(0,'decoys.teb.smi')]:
                path=a.cache/(target+'-'+file);name=f'data/dudez/{target}/{file}';meta=member(z,name,path);label_sources.append(meta)
                for line in path.read_text(encoding='utf-8').splitlines():
                    if not line.strip():continue
                    fields=line.split();key=fields[1]
                    if key in labels and labels[key]!=label:raise ValueError('Conflicting author labels')
                    labels[key]=label
            sdf=a.cache/(target+'-vina.sdf');meta=member(z,f'data/docking_poses/Vina/{target.lower()}/{target.lower()}_docked.sdf',sdf);sources += label_sources+[meta]
            data=[];invalid=0
            with sdf.open('rb') as f:
                for mol in Chem.ForwardSDMolSupplier(f,removeHs=True):
                    if mol is None:invalid+=1;continue
                    fields=re.split('_| ',mol.GetProp('_Name'));compound=fields[0]+'_'+fields[1]
                    score=float(json.loads(mol.GetProp('meeko'))['free_energy']);key=re.split('_| |-',compound)[0]
                    if key not in labels:raise ValueError('Unmapped author compound '+key)
                    data.append((compound,score,labels[key]))
            frame=pd.DataFrame(data,columns=['compound_id','score','label']);best=frame.sort_values('score').groupby('compound_id').head(1)
            scores=best[['score','label']].values.tolist();yy=best['label'].tolist();xx=best['score'].tolist()
            ef=Scoring.CalcEnrichment(scores,1,[.01,.05]);row=dict(target=target,author_states=len(best),author_active_states=int(sum(yy)),author_decoy_states=len(yy)-int(sum(yy)),author_unique_label_ids=len(labels),invalid_sdf_records=invalid,pose_records=len(data),AUC_author_convention=Scoring.CalcAUC(scores,1),EF1_author_convention=ef[0],EF5_author_convention=ef[1],AUC_tie_aware=roc_auc(yy,xx),EF1_tie_aware=enrichment(yy,xx,.01),EF5_tie_aware=enrichment(yy,xx,.05))
            results.append(row);best.to_csv(a.cache/(target+'-scores.csv'),index=False);print(json.dumps(row),flush=True)
    output=dict(publication='Vu, Fooladi, Kirchmair (2025), Integrating Machine Learning-Based Pose Sampling with Established Scoring Functions for Virtual Screening',doi='10.1021/acs.jcim.5c00380',source=URL,archive_size=SIZE,advertised_archive_md5='baa1d2f4659c03a43eeb9bf82cc9681a',whole_archive_md5_verified=False,verification='Every selected ZIP member CRC verified by ZipFile and SHA256 recorded; only byte ranges downloaded',downloaded_compressed_bytes=raw.downloaded,author_code='https://github.com/lan-codes/Benchmark_VS/blob/main/utils/analysis_utils.py',protocol='Authors: RDKit, MMFF94, Meeko; Vina exhaustiveness 32; up to 30 poses. Best score per compound/protonation state, following lig_states=True in author analysis.',interpretation='Contextual same-target comparison, not controlled head-to-head: protomer-level author population and preparation/budget differ from native molecule-level failed-bottom denominator. Author convention reconstructed from published raw outputs; tie-aware recomputation also supplied.',sources=sources,targets=results)
    a.out.write_text(json.dumps(output,indent=2),encoding='utf-8')
if __name__=='__main__':main()
