import pandas as pd,numpy as np,glob,re
TISSUE={'OSD-48':'liver','OSD-137':'liver','OSD-245':'liver','OSD-379':'liver','OSD-242':'liver','OSD-686':'liver','OSD-244':'thymus','OSD-421':'thymus','OSD-515':'thymus','OSD-289':'thymus','OSD-102':'kidney','OSD-163':'kidney','OSD-253':'kidney','OSD-99':'EDL','OSD-101':'gastrocnemius','OSD-104':'soleus','OSD-103':'quadriceps','OSD-105':'tibialis ant.','OSD-580':'heart','OSD-98':'adrenal','OSD-419':'gastrocnemius R'}
MISSION={'OSD-48':'RR-1','OSD-137':'RR-3','OSD-245':'RR-6','OSD-379':'RR-8','OSD-242':'RR-9','OSD-686':'MHU-2','OSD-244':'RR-6','OSD-421':'RR-9','OSD-515':'RR-23','OSD-289':'MHU','OSD-102':'RR-1','OSD-163':'RR-3','OSD-253':'RR-7','OSD-99':'RR-1','OSD-101':'RR-1','OSD-104':'RR-1','OSD-103':'RR-1','OSD-105':'RR-1','OSD-580':'RR-17','OSD-98':'RR-1','OSD-419':'RR-1'}
def load(d):
    c=pd.read_csv(f'data/{d}_counts.csv',index_col=0); s=pd.read_csv(f'data/{d}_sheet.csv')
    c=c.loc[:,[x for x in c.columns if np.issubdtype(c[x].dtype,np.number)]]
    return c,s
def strata():
    for d in TISSUE:
        c,s=load(d)
        fc=[x for x in s.columns if x.startswith('Factor Value') and 'Spaceflight' not in x and 'Spike' not in x]
        sf=[x for x in s.columns if 'Factor Value[Spaceflight]' in x][0]
        s=s.copy(); s['_k']=s[fc].fillna('NA').astype(str).apply('|'.join,axis=1) if fc else 'all'
        for k,g in s.groupby('_k'):
            names=dict(zip(g['Sample Name'],g[sf]))
            yield d,k,{x:y for x,y in names.items() if x in c.columns},c
if __name__=='__main__':
    from collections import Counter
    for d,k,n,c in strata(): print(d,TISSUE[d],MISSION[d],k,dict(Counter(n.values())),c.shape)
