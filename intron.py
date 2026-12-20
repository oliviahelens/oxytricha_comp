"""Secondary inspection of the L7A locus. GFF exon ends at 487 and resumes at 546 (1-based)."""
import pandas as pd
a=pd.read_csv('fragments.csv')
a=a[a.accession=='AMCR01011772.1'].copy()
def overlap(x):
    return max(0,min(x+101,545)-max(x,487))
a['intronic_bases']=a[['start','end_read_start']].apply(lambda v:max(map(overlap,v)),axis=1)
a=a[a.intronic_bases>=25]
a.to_csv('intron.csv',index=False)
print(a.groupby(['anchor','hour','sample']).size(),len(a.drop_duplicates(['start','end_read_start'])))
