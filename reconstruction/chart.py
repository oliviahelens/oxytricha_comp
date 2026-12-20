import pandas as pd
v=pd.read_csv('variants.csv');j=pd.read_table('joins.tsv')
n=j.kind.isin(['inverted','reverse']).sum()
a=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 400" width="860" height="400" role="img" aria-label="Assembly differences per 100 joins before and after alternative germline matches are removed">','<rect width="860" height="400" fill="#f8faf9"/>','<g font-family="Arial, sans-serif" fill="#132c3e">']
def label(x,y,s,size=16,w=400):
 a.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}">{s}</text>')
label(32,42,'Apparent substitutions at complex joins',26,700)
label(32,70,'Distinct assembly differences per 100 inferred joins in Oxytricha',17)
for k,z in enumerate([v,v[v.length<19]]):
 y=112+k*136
 rates=[100*sum(z['complex'])/n,100*sum(~z['complex'])/(len(j)-n)]
 label(32,y,['All candidate sites','Excluding sites with an alternative germline match of 19+ bases'][k],18,700)
 for r,(t,c,val) in enumerate(zip(['Reordered or inverted','Forward, same order'],['#186960','#71869c'],rates)):
  h=y+15+36*r
  label(32,h+19,t)
  a.append(f'<rect x="224" y="{h}" width="{val*78}" height="24" fill="{c}"/>')
  label(234+val*78,h+19,f'{val:.2f}',16,700)
 label(755,y+52,f'{rates[0]/rates[1]:.2f}×',21,700)
label(32,380,'1,194 complex joins and 51,759 forward joins. An alternative match is a possible DNA source.',15)
open('joins.svg','w').write('\n'.join(a+['</g></svg>'])+'\n')
