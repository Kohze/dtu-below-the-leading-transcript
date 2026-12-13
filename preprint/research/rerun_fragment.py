"""Optional raw reproduction with kallisto 0.48.0. Use a fresh copy of the package."""
from pathlib import Path
import pandas as pd, subprocess, hashlib, json, os, sys
p=Path(__file__).resolve().parent
prev=p.parent/'extension'
raw=p/'raw'
out=p/'rebuild'
index=raw/'kallisto_M21.idx'
def digest(path,method='sha256'):
 with path.open('rb') as stream:return hashlib.file_digest(stream,method).hexdigest()
idxhash=digest(index)
exe=os.environ.get('KALLISTO','kallisto')
tab=pd.read_table(p/'length_sources.tsv')
assert idxhash==pd.read_table(prev/'strand_samples.tsv').index_hash.iloc[0]
for name,g in pd.read_table(prev/'telencephalon_fastq_sources.tsv').groupby('run'):
 g=g.sort_values('mate')
 for f in g.itertuples():assert digest(raw/f.file,'md5')==f.md5
 for k,sub in [('pair','GSE252922/uniform'),('first','harmonized/strand_SE'),('fit','harmonized/rf_mean_SE'),('second','harmonized/mate2_SE')]:
    folder=out/sub/name
    folder.mkdir(exist_ok=True,parents=True)
    z=g if k=='pair' else g[g.mate==(2 if k=='second' else 1)]
    rec=tab[(tab.run==name)&(tab['mode']==k)].iloc[0]
    mode=['--rf-stranded'] if k=='pair' else ['--single','--fr-stranded' if k=='second' else '--rf-stranded','-l',str(mu) if k=='fit' else '200','-s','30']
    cmd=[exe,'quant',*mode,'-i',str(index),'-o',str(folder),'-t','1',*[str(raw/f) for f in z.file]]
    subprocess.run(cmd,check=True)
    text=(folder/'run_info.json').read_text()
    info=json.loads(text.rsplit('"call":',1)[0]+'"call":'+json.dumps(cmd)+'}')
    assert info['n_processed']==rec.fragments and info['n_targets']==141767 and info['kallisto_version']=='0.48.0'
    info.update(index=idxhash,sha=digest(folder/'abundance.tsv'),md5=z.md5.tolist())
    assert info['sha']==rec.sha256,(name,k,'platform or input difference')
    if k=='pair':
        t=pd.read_table(folder/'abundance.tsv').query('1400<=length<8000')
        mu=round((t.length-t.eff_length+1).median(),2)
        assert abs(mu-rec.mean_nt)<1.e-6
    (folder/'check.json').write_text(json.dumps(info,indent=2))
subprocess.run([sys.executable,'-B',p/'length_prepare.py',out,prev],check=True)
