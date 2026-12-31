# Spaceflight variability pilot

Does spaceflight change how much animals in the same cohort differ from each other? This pilot compares the spread of gene expression in flight and ground rodents, using public GeneLab count tables from NASA's Open Science Data Repository (OSDR).

## Run it

```
pip install pandas numpy scipy matplotlib requests
python fetch_all.py   # download count tables and run sheets into data/
python pilot.py       # first group of datasets, writes pilot_strata.csv
python muscle.py      # RR-1 muscles, permuting whole animals
python heldout.py     # second group of datasets, writes heldout.csv
python meta.py        # gene-level agreement between missions
python final.py       # pooled estimates and Figure 1
```

## What the pilot found

The measure is the median, across expressed genes, of the bias-corrected log ratio of flight to ground standard deviation (lnVR).

| Tissue | Comparisons | Pooled lnVR | 95% CI |
|---|---|---|---|
| Thymus | 5 | 0.19 | 0.08 to 0.30 |
| Soleus | 2 | 0.20 | 0.07 to 0.33 |
| Liver | 8 | 0.05 | -0.03 to 0.13 |
| Kidney | 5 | 0.01 | -0.07 to 0.10 |
| Spleen | 4 | 0.07 | -0.05 to 0.18 |

A prediction fixed after the first group (thymus and all leg muscles rise) was not confirmed when five new datasets were pooled: 0.06, -0.03 to 0.15. Treating soleus separately from faster muscles was decided after seeing the data. The genes with higher spread did not match between the RR-9 and RR-23 thymus.

RR-7 flight and ground groups have different recorded lighting. Several comparisons have five to seven animals per group, so single-gene results are not reliable.

## AI use

Claude Opus 5.6 (Anthropic), run as an agent in the Aside browser on December 30, 2026, suggested the question and wrote and ran this code.

## Data

NASA Open Science Data Repository, https://osdr.nasa.gov. Dataset IDs are listed in `fetch_all.py`.
