"""Optional raw reconstruction. Place FASTQ files in raw/ and provide the M21 index."""
from pathlib import Path
import pandas as pd, subprocess, hashlib, json, os
p=Path(__file__).resolve().parent
raw=p/'raw'
out=p/'rebuild'
index=raw/'kallisto_M21.idx'
def digest(path,method='sha256'):
 with path.open('rb') as stream:return hashlib.file_digest(stream,method).hexdigest()
idxhash=digest(index)
exe=os.environ.get('KALLISTO','kallisto')
def quantify(name,files,md5,n,paired=False,reverse=False):
 folder=out/('GSE252922/uniform' if paired else ('harmonized/strand_SE' if reverse else 'harmonized/uniform_SE'))/name
 folder.mkdir(exist_ok=True,parents=True)
 for f,h in zip(files,md5):
    if digest(f,'md5')!=h:raise ValueError(f'Check input digest for {f}')
 mode=['--rf-stranded'] if paired else ['--single','-l','200','-s','30']
 if reverse:mode.insert(1,'--rf-stranded')
 cmd=[exe,'quant',*mode,'-i',str(index),'-o',str(folder),'-t','1',*map(str,files)]
 subprocess.run(cmd,check=True)
 text=(folder/'run_info.json').read_text()
 info=json.loads(text.rsplit('"call":',1)[0]+'"call":'+json.dumps(cmd)+'}')
 assert info['n_processed']==n and info['n_targets']==141767 and info['kallisto_version']=='0.48.0'
 info.update(index=idxhash,sha=digest(folder/'abundance.tsv'),md5=md5)
 dest=folder/('verified.json' if paired else 'check.json')
 dest.write_text(json.dumps({'info':info} if paired else info,indent=2))
for name,z in pd.read_table(p/'forebrain_sources.tsv').groupby('rsem'):
 quantify(name,[raw/(r+'.fastq.gz') for r in z.file],list(z.md5),int(z.reads.sum()))
for name,g in pd.read_table(p/'telencephalon_fastq_sources.tsv').groupby('run'):
 g=g.sort_values('mate')
 for paired in [True,False]:
    z=g if paired else g[g.mate==1]
    quantify(name,[raw/r for r in z.file],list(z.md5),int(z.spots.iloc[0]),paired)


    if not paired:quantify(name,[raw/r for r in z.file],list(z.md5),int(z.spots.iloc[0]),False,True)
