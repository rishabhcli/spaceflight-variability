import warnings;warnings.filterwarnings('ignore')
from pilot import *
import re
M=[];ids=None
for d,k,c,f,q in matched():
    if d in('OSD-99','OSD-101','OSD-103','OSD-104','OSD-105'):
        g=lambda x:re.findall(r'M\d+',x)[-1]
        A,_=filt(c,f,q);M.append((d,{g(x):A[:,i] for i,x in enumerate(f+q)},{g(x):(i<len(f)) for i,x in enumerate(f+q)}))
an=sorted(set().union(*[m[1] for m in M]));lab={}
for m in M: lab.update(m[2])
print(an,lab,[len(m[1]) for m in M])
def stat(L,center):
    o=[]
    for d,X,_ in M:
        a=[x for x in X if L[x]];b=[x for x in X if not L[x]]
        o.append(np.median(lnvr(np.stack([X[x] for x in a],1),np.stack([X[x] for x in b],1))))
    return np.mean(o)
obs=stat(lab,0)
for d,X,_ in M:
    for s in(True,False):
        k=[x for x in X if lab[x]==s];mu=np.mean([X[x] for x in k],0)
        for x in k:X[x]=X[x]-mu
nul=[]
v=np.array([lab[a] for a in an])
for _ in range(1000):
    p=rng.permutation(v);nul.append(stat(dict(zip(an,p)),1))
nul=np.array(nul);print('RR-1 five-muscle mean lnVR=%.3f null sd=%.3f p=%.3f'%(obs,nul.std(),(1+(np.abs(nul)>=abs(obs)).sum())/1001))
