import warnings;warnings.filterwarnings('ignore')
import requests,os
from pilot import *
from scipy import stats
T=pd.read_csv('pilot_strata.csv')
grp={'liver':'liver','thymus':'thymus','kidney':'kidney','heart':'heart','adrenal':'adrenal'}
T['group']=T.tissue.map(grp).fillna('hindlimb muscle')
def dl(y,s):
    w=1/s**2;m=(w*y).sum()/w.sum();Q=(w*(y-m)**2).sum();k=len(y)
    t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())) if k>1 else 0
    w=1/(s**2+t2);m=(w*y).sum()/w.sum();se=w.sum()**-.5
    return m,se,2*stats.norm.sf(abs(m/se)),t2,k
print('RE pooled (null-permutation SE)')
for g,x in list(T.groupby('group'))+[('kidney excl RR-7 (light mismatch)',T[(T.group=='kidney')&(T.mission!='RR-7')]),('non thymus/muscle, excl RR-7',T[~T.group.isin(['thymus','hindlimb muscle'])&(T.mission!='RR-7')])]:
    m,se,p,t2,k=dl(x.med_lnVR.values,x.null_sd.values);print(f'{g:36s} k={k} lnVR={m:.3f} [{m-1.96*se:.3f},{m+1.96*se:.3f}] SDratio={np.exp(m):.2f} p={p:.4f} tau2={t2:.3f}')
S={(d,k):(c,f,q) for d,k,c,f,q in matched()}
def pairperm(keys,B=500):
    common=None;D=[]
    for key in keys:
        c,f,q=S[key];A,idx=filt(c,f,q);df=pd.DataFrame(A,index=idx);df=df[~df.index.duplicated()];D.append((df,len(f)));common=df.index if common is None else common.intersection(df.index)
    M=[(df.loc[common].to_numpy(),n) for df,n in D]
    V=np.array([lnvr(A[:,:n],A[:,n:]) for A,n in M])
    rho=lambda V:np.mean([stats.spearmanr(V[i],V[j])[0] for i in range(len(V)) for j in range(i)])
    obs=rho(V);nul=[]
    for _ in range(B):
        W=[]
        for A,n in M:
            R=A.copy();R[:,:n]-=R[:,:n].mean(1,keepdims=True);R[:,n:]-=R[:,n:].mean(1,keepdims=True);p=rng.permutation(A.shape[1]);W.append(lnvr(R[:,p[:n]],R[:,p[n:]]))
        nul.append(rho(np.nan_to_num(np.array(W))))
    nul=np.array(nul);return common,V,obs,nul,(1+(nul>=obs).sum())/(B+1)
sets={'thymus (RR-9, RR-23)':[('OSD-421','all'),('OSD-515','all')],
'thymus (RR-6 LAR, RR-6 ISS-T, RR-9, RR-23)':[('OSD-244','Upon euthanasia'),('OSD-244','Carcass'),('OSD-421','all'),('OSD-515','all')],
'liver ISS-T/carcass (RR-1,RR-6,RR-8y,RR-8o)':[('OSD-48','Carcass'),('OSD-245','Carcass'),('OSD-379','Carcass | 10 to 12 week'),('OSD-379','Carcass | 32 week')]}
out={}
for n,ks in sets.items():
    common,V,obs,nul,p=pairperm(ks);out[n]=(common,V);print(f'{n}: genes {len(common)} mean pairwise rho={obs:.3f} null {nul.mean():.3f}+/-{nul.std():.3f} p={p:.3f}')
# is variability just mean shift?
for key in [('OSD-421','all'),('OSD-515','all'),('OSD-104','all'),('OSD-101','all')]:
    c,f,q=S[key];A,idx=filt(c,f,q);n=len(f);v=lnvr(A[:,:n],A[:,n:]);sh=np.abs(A[:,:n].mean(1)-A[:,n:].mean(1));lo=sh<np.quantile(sh,.25);R=A[:,:n]-A[:,:n].mean(1,keepdims=True);sv=np.linalg.svd(R,compute_uv=False)**2;R2=A[:,n:]-A[:,n:].mean(1,keepdims=True);sg=np.linalg.svd(R2,compute_uv=False)**2
    print(key[0],TISSUE[key[0]],'rho(lnVR,|shift|)=%.2f'%stats.spearmanr(v,sh)[0],'median lnVR in least-shifted quartile=%.3f'%np.median(v[lo]),'PC1 share of within-group var flight/ground %.2f/%.2f'%(sv[0]/sv.sum(),sg[0]/sg.sum()))
common,V=out['thymus (RR-9, RR-23)']
Z=pd.Series(V.mean(0),index=common)
# symbols + hallmark
r=requests.post('https://mygene.info/v3/query',data={'q':','.join(common[:1000]),'scopes':'ensembl.gene','fields':'symbol','species':'mouse'});sym={}
for i in range(0,len(common),1000):
    for x in requests.post('https://mygene.info/v3/query',data={'q':','.join(common[i:i+1000]),'scopes':'ensembl.gene','fields':'symbol','species':'mouse'}).json():
        if 'symbol' in x: sym[x['query']]=x['symbol'].upper()
Z.index=[sym.get(i,i) for i in Z.index];Vs=pd.DataFrame(V.T,index=Z.index,columns=['RR-9','RR-23'])
txt=requests.get('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020').text
H={l.split('\t')[0]:set(x.split(',')[0].upper() for x in l.split('\t')[2:] if x) for l in txt.strip().split('\n')}
res=[]
for h,g in H.items():
    k=Vs.index.isin(g)
    if k.sum()>=15:
        a=[stats.mannwhitneyu(Vs[c][k],Vs[c][~k]) for c in Vs];res.append((h,k.sum(),*[Vs[c][k].median() for c in Vs],max(x.pvalue for x in a)))
R=pd.DataFrame(res,columns=['set','n','RR9','RR23','maxp']);R=R[np.sign(R.RR9-Vs['RR-9'].median())==np.sign(R.RR23-Vs['RR-23'].median())].sort_values('maxp')
print('median all genes',Vs.median().round(3).to_dict());print(R.head(12).round(4).to_string())
R.to_csv('thymus_hallmark.csv',index=False);Vs.to_csv('thymus_gene_lnVR.csv')
