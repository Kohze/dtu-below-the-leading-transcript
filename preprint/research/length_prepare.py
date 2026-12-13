from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,sys,io
p=Path(__file__).parent
q=Path(sys.argv[1])
prev=Path(sys.argv[2])
def read(f):return pd.read_table(f)
def digest(b):return hashlib.sha256(b).hexdigest()
original=read(prev/'mode_by_gene.tsv.gz')
meta=read(prev/'matrix_samples.tsv')
stranded=read(prev/'strand_samples.tsv')
axis=read(prev/'matched_axis.tsv.gz')
tab=axis.merge(original[['gene','leader']],left_on='gene_id',right_on='gene',how='inner')
tab['main']=tab.transcript_id==tab.leader
tab=tab.sort_values(['gene','main','transcript_id'],ascending=[True,False,True]).reset_index(drop=True)
assert tab.gene.nunique()==8600 and tab.groupby('gene').main.sum().eq(1).all()
sources=read(prev/'telencephalon_fastq_sources.tsv').query('mate==1').sort_values(['sex','age','run'])
checks=[];raw={};lens=[]
for mode,base in [('pair','GSE252922/uniform'),('first','harmonized/strand_SE'),('fit','harmonized/rf_mean_SE'),('second','harmonized/mate2_SE')]:
 data=[]
 if mode=='second':sources=read(prev/'telencephalon_fastq_sources.tsv').query('mate==2').sort_values(['sex','age','run'])
 for i,r in enumerate(sources.itertuples()):
    folder=q/base/r.run
    b=(folder/'abundance.tsv').read_bytes()
    g=pd.read_table(io.BytesIO(b))
    h=digest(b)
    if mode=='pair':
        expected=meta[(meta['mode']=='original')&(meta.name==r.run)].iloc[0].abundance_digest
        assert h==expected
        z=g.query('1400<=length<8000');mu=round((z.length-z.eff_length+1).median(),2)
        lens.append(mu)
    else:
        info=json.loads((folder/'check.json').read_bytes())
        assert h==info['sha'] and info['n_processed']==r.spots and info['md5']==[r.md5] and info['index']==stranded.index_hash.iloc[0]
        assert info['kallisto_version']=='0.48.0'
        opts=info['call'];assert ('--fr-stranded' if mode=='second' else '--rf-stranded') in opts and '--single' in opts and opts[opts.index('-s')+1]=='30'
        mu=float(opts[opts.index('-l')+1])
        assert mu==(200 if mode in ['first','second'] else lens[i])
        if mode=='first':assert h==stranded.set_index('run').loc[r.run,'sha256']
    g.index=g.target_id.str.split('|',regex=False).str[0]
    z=g.loc[tab.transcript_id]
    assert (z.target_id.str.split('|',regex=False).str[1].values==tab.gene.values).all()
    if 'length' not in tab:tab['length']=z.length.values
    assert (tab.length.values==z.length.values).all()
    data.append(z[['est_counts','eff_length','tpm']].values)
    checks.append([mode,r.run,r.age,r.sex,r.spots,mu,h])
 raw[mode]=np.array(data)
pd.DataFrame(checks,columns='mode run age sex fragments mean_nt sha256'.split()).to_csv(p/'length_sources.tsv',sep='\t',index=False)
tab[['gene','transcript_id','main','length']].to_csv(p/'length_axis.tsv.gz',sep='\t',index=False)
np.savez_compressed(p/'length_data.npz',**raw)
print('retained',len(tab),'means',lens)
