import numpy as np,pandas as pd,json,sys
from load import *
rng=np.random.default_rng(2027)
def matched():
    for d in TISSUE:
        c,s=load(d)
        sf='Factor Value[Spaceflight]'; F=lambda x:s.get(f'Factor Value[{x}]')
        key=pd.Series('all',index=s.index)
        if d in('OSD-48','OSD-245','OSD-244'): key=F('Dissection Condition').fillna('NA')
        if d=='OSD-379': key=F('Dissection Condition')+' | '+F('Age')
        if d=='OSD-580': key=F('Age').astype(str)+' | '+F('Euthanasia Location').fillna('NA').astype(str).map(lambda x:x)
        if d=='OSD-253': key=F('Strain')+' | '+F('Duration').astype(str)
        if d in('OSD-289','OSD-686'):
            m=F('Space Mission').astype(str) if F('Space Mission') is not None else pd.Series('MHU-2',index=s.index)
            key=m.where(F('Altered Gravity')!='1G by centrifugation','drop')
        for k,g in s.groupby(key):
            f=[x for x in g.loc[g[sf]=='Space Flight','Sample Name'] if x in c.columns]
            q=[x for x in g.loc[g[sf]=='Ground Control','Sample Name'] if x in c.columns]
            if min(len(f),len(q))>=5: yield d,k,c,f,q
def lnvr(X,Y):  # flight,ground gene x n
    a,b=X.shape[1],Y.shape[1]
    return np.log(X.std(1,ddof=1)/Y.std(1,ddof=1))+1/(2*(a-1))-1/(2*(b-1))
def filt(c,f,q):
    A=c[f+q].to_numpy(float); lo=np.quantile(c.to_numpy(float).mean(1),.4)
    k=(A.mean(1)>lo)&(A[:,:len(f)].std(1)>1e-6)&(A[:,len(f):].std(1)>1e-6)
    return A[k],c.index[k]
if __name__=='__main__':
    rows=[];G={}
    for d,k,c,f,q in matched():
        A,idx=filt(c,f,q); n=len(f)
        X,Y=A[:,:n],A[:,n:]; v=lnvr(X,Y); obs=np.median(v)
        R=np.hstack([X-X.mean(1,keepdims=True),Y-Y.mean(1,keepdims=True)])
        # scale residuals so both arms have equal expected variance under exchange when n differ
        R[:,:n]*=np.sqrt(n/(n-1)); R[:,n:]*=np.sqrt((A.shape[1]-n)/(A.shape[1]-n-1))
        nul=[]
        for _ in range(500):
            p=rng.permutation(A.shape[1]); nul.append(np.median(lnvr(R[:,p[:n]],R[:,p[n:]])))
        nul=np.array(nul); p=(1+np.sum(np.abs(nul-nul.mean())>=abs(obs-nul.mean())))/501
        # leave-one-animal-out range
        loo=[np.median(lnvr(np.delete(X,i,1),Y)) for i in range(n)]+[np.median(lnvr(X,np.delete(Y,i,1))) for i in range(Y.shape[1])]
        rows.append(dict(osd=d,tissue=TISSUE[d],mission=MISSION[d],stratum=k,nF=n,nG=Y.shape[1],genes=len(idx),med_lnVR=obs,frac_up=np.mean(v>0),null_sd=nul.std(),p=p,loo_min=min(loo),loo_max=max(loo)))
        G[(d,k)]=pd.Series(v,index=idx)
    T=pd.DataFrame(rows);T.to_csv('pilot_strata.csv',index=False)
    pd.set_option('display.width',220,'display.max_columns',20);print(T.round(3).to_string())
    pd.DataFrame({' :: '.join(k):v[~v.index.duplicated()] for k,v in G.items()}).to_pickle('lnvr.pkl')
