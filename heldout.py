import warnings;warnings.filterwarnings('ignore')
from pilot import *
from scipy import stats
rng=np.random.default_rng(7)
SETS=[('OSD-770','soleus','RR-23','target'),('OSD-666','quadriceps','RR-23','target'),('OSD-665','EDL','RR-23','target'),('OSD-422','gastrocnemius (rat)','SLS-1','target'),('OSD-423','thymus (rat)','SLS-2','target'),
('OSD-420','spleen','RR-9','comparison'),('OSD-246','spleen','RR-6 LAR','comparison'),('OSD-246','spleen','RR-6 ISS-T','comparison'),('OSD-506','spleen','RR-23','comparison'),
('OSD-935','soleus/HU+X-ray+CORT','ground analog','analog'),('OSD-295a','soleus HU 6mo','ground analog','analog'),('OSD-295b','soleus HU 22-24mo','ground analog','analog')]
def run(A,n,B=1000):
    X,Y=A[:,:n],A[:,n:];m=A.shape[1]-n;v=lnvr(X,Y);obs=np.median(v)
    R=np.hstack([(X-X.mean(1,keepdims=True))*np.sqrt(n/(n-1)),(Y-Y.mean(1,keepdims=True))*np.sqrt(m/(m-1))])
    nul=np.array([np.median(lnvr(R[:,p[:n]],R[:,p[n:]])) for p in (rng.permutation(n+m) for _ in range(B))])
    loo=[np.median(lnvr(np.delete(X,i,1),Y)) for i in range(n)]+[np.median(lnvr(X,np.delete(Y,i,1))) for i in range(m)]
    return obs,np.mean(v>0),nul.std(),(1+(np.abs(nul-nul.mean())>=abs(obs-nul.mean())).sum())/(B+1),min(loo),max(loo),v
rows=[]
for d,t,m,role in SETS:
    base=d.rstrip('ab');c,s=load(base)
    if 'Normalized_Counts' in '' or c.to_numpy(float).max()>100:c=np.log2(c+1)
    fac=[x for x in s if 'Factor Value' in x]
    if base=='OSD-246':
        s=s[s['Factor Value[Dissection Condition]']==('Carcass' if 'ISS' in m else 'Upon euthanasia')]
    if base=='OSD-295':
        s=s[s['Factor Value[Age]'].eq('6 month' if d[-1]=='a' else '22-24 month')]
        tc=[x for x in fac if s[x].astype(str).str.contains('3 day').any()][0];s=s[~s[tc].astype(str).str.contains('3 day')]
    hu=[x for x in fac if s[x].isin(['Space Flight','Hindlimb Unloaded']).any()][0]
    sn='Sample Name' if 'Sample Name' in s else s.columns[0]
    f=[x for x in s.loc[s[hu].isin(['Space Flight','Hindlimb Unloaded']),sn] if x in c];q=[x for x in s.loc[s[hu].isin(['Ground Control','Normally Loaded Control']),sn] if x in c]
    if min(len(f),len(q))<4:print(d,'skip',len(f),len(q),list(c)[:2],s[sn].head(2).tolist());continue
    A,idx=filt(c,f,q);o=run(A,len(f));rows.append((d,t,m,role,len(f),len(q),len(idx),*o[:-1]))
H=pd.DataFrame(rows,columns='osd tissue mission role nF nG genes med_lnVR frac_up null_sd p loo_min loo_max'.split());H.to_csv('heldout.csv',index=False)
pd.set_option('display.width',200);print(H.round(3).to_string())
