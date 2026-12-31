"""Download GeneLab count tables and run sheets used by the pilot. Run: python fetch_all.py"""
import requests,re,os
from concurrent.futures import ThreadPoolExecutor
IDS=[48,137,245,379,242,686,244,421,515,289,102,163,253,99,101,103,104,105,580,98,419,770,666,665,422,423,420,246,506,935,295]
os.makedirs('data',exist_ok=True)
def get(i):
    d=f'OSD-{i}';fl=requests.get(f'https://visualization.osdr.nasa.gov/biodata/api/v2/dataset/{d}/files/?format=json',timeout=60).json()[d]['files'];K=[k for k in fl if k.endswith('.csv') and 'rna_seq' in k]
    p=lambda *r:next((k for x in r for k in K if re.search(x,k)),None)
    for n,f in(('counts',p('VST_Counts_rRNArm','VST_Counts','Normalized_Counts')),('sheet',p('bulkRNASeq.*runsheet','rna_seq_SampleTable'))):
        open(f'data/{d}_{n}.csv','wb').write(requests.get(fl[f]['URL'],timeout=120).content)
    return d
with ThreadPoolExecutor(8) as ex: print(list(ex.map(get,IDS)))
