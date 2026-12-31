import pandas as pd,numpy as np
from scipy import stats
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
P=pd.read_csv('pilot_strata.csv');P['role']='discovery';H=pd.read_csv('heldout.csv')
def dl(x):
    y,s=x.med_lnVR.values,x.null_sd.values;w=1/s**2;m=(w*y).sum()/w.sum();Q=(w*(y-m)**2).sum();k=len(y)
    t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())) if k>1 else 0
    w=1/(s**2+t2);m=(w*y).sum()/w.sum();se=w.sum()**-.5;return dict(k=k,m=round(m,3),lo=round(m-1.96*se,3),hi=round(m+1.96*se,3),se=round(se,3),SDr=round(np.exp(m),2),p=round(2*stats.norm.sf(abs(m/se)),4),t2=round(t2,3))
A=pd.concat([P,H[H.role!='analog']]);A['t']=A.tissue.str.replace(' (rat)','',regex=False)
G={'Thymus':A[A.t=='thymus'],'Soleus':A[A.t=='soleus'],'Fast/mixed leg muscle':A[A.t.isin(['EDL','gastrocnemius','quadriceps','tibialis ant.'])],'Liver':A[A.t=='liver'],'Kidney':A[(A.t=='kidney')],'Spleen':A[A.t=='spleen'],'Heart':A[A.t=='heart'],'Adrenal':A[A.t=='adrenal']}
R={g:dl(x) for g,x in G.items()}
for g,r in R.items():print(g,r)
print('held-out targets',dl(H[H.role=='target']));print('EDL only',dl(A[A.t=='EDL']))
print('null_sd by n: ',A.assign(n=A[['nF','nG']].min(axis=1)).groupby('n').null_sd.median().round(3).to_dict())
print('datasets',A.osd.nunique(),'strata',len(A),'samples',int((A.nF+A.nG).sum()))
fig,ax=plt.subplots(1,2,figsize=(6.5,2.35),gridspec_kw=dict(width_ratios=[1.25,1]));a=ax[0]
for i,(g,x) in enumerate(G.items()):
    y=len(G)-i;r=R[g];hot=g in('Thymus','Soleus');col='#b3261e' if hot else '#5f6b7a'
    for j,(_,z) in enumerate(x.iterrows()): a.plot(z.med_lnVR,y+.22,'o',ms=3.2,mfc='none' if z.role!='discovery' else col,mec=col,mew=.8,alpha=.75)
    a.plot([r['lo'],r['hi']],[y-.12]*2,color=col,lw=1.8);a.plot(r['m'],y-.12,'D',color=col,ms=4.5)
a.set_yticks(range(1,len(G)+1),[f"{g} ({R[g]['k']})" for g in list(G)[::-1]],fontsize=7);a.axvline(0,color='k',lw=.6,ls=':');a.set_xlabel('Median ln(SD flight / SD ground)',fontsize=7);a.tick_params(axis='x',labelsize=7);a.set_title('a  Animal-to-animal spread, by tissue',fontsize=7.5,loc='left')
b=ax[1];rows=[('Flight, RR-1',P[P.osd=='OSD-104'].iloc[0],1),('Flight, RR-23',H[H.osd=='OSD-770'].iloc[0],1),('Unload+X-ray+CORT',H[H.osd=='OSD-935'].iloc[0],0),('Unloading, 6 mo',H[H.osd=='OSD-295a'].iloc[0],0),('Unloading, 22-24 mo',H[H.osd=='OSD-295b'].iloc[0],0)]
for i,(n,z,h) in enumerate(rows):
    y=len(rows)-i;col='#b3261e' if h else '#1f5f8b';b.plot([z.med_lnVR-1.96*z.null_sd,z.med_lnVR+1.96*z.null_sd],[y,y],color=col,lw=1.8);b.plot(z.med_lnVR,y,'D',color=col,ms=4.5)
b.set_yticks(range(1,6),[r[0] for r in rows[::-1]],fontsize=7);b.axvline(0,color='k',lw=.6,ls=':');b.tick_params(axis='x',labelsize=7);b.set_xlabel('Median ln(SD exposed / SD control)',fontsize=7);b.set_title('b  Soleus, flight and ground analogs',fontsize=7.5,x=-.45,loc='left')
for q in ax:[q.spines[s].set_visible(False) for s in('top','right')]
plt.tight_layout(pad=.4);plt.savefig('fig1.png',dpi=300);plt.savefig('fig1.svg')
