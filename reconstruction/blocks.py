import pandas as pd,numpy as np,sys
for sp in sys.argv[1:]:
 h=pd.read_table(sp+'.hits',names=['id','x','s','y','d'],dtype='int32')
 unique=h.groupby('id').size()
 h=h[h.s>0].sort_values(['id','x']).reset_index(drop=True)
 h['o']=h.y-h.d*h.x
 h['run']=((h.x.diff()!=12)|h[['id','s','d','o']].diff().ne(0).any(axis=1)).cumsum()
 a=h.groupby('run').agg(id=('id','first'),s=('s','first'),x=('x','min'),last=('x','max'),y=('y','first'),d=('d','first'),o=('o','first'),n=('x','size')).reset_index(drop=True)
 del h
 info=pd.read_table(sp+'.info',names=['id','acc','name','length','gc','caps'],index_col=0)
 info['unique']=unique/((info.length-25)//12+1)
 for m in [2,4]:
  b=a[a.n>=m].copy()
  tot=b.groupby('id').n.sum()
  mass=b.groupby(['id','s']).n.sum().reset_index()
  top=mass.sort_values(['id','n','s']).drop_duplicates('id',keep='last')
  b=b.merge(top[['id','s']],on=['id','s']).sort_values(['id','x'])
  b['flip']=b.d!=b.d.shift()
  b['dist']=b.d*(b.y-b.y.shift())-(b.x-b.x.shift())
  b['rev']=(b.y-b.y.shift())*b.d< -50
  b['cross']=b['flip']|b.rev
  b['gap']=(~b['flip'])&(b.dist>=10)
  b.loc[b.id.diff()!=0,['cross','gap']]=False
  g=b.groupby('id').agg(s=('s','first'),mass=('n','sum'),cross=('cross','sum'),gap=('gap','sum'),xmin=('x','min'),xmax=('last','max'))
  g=g.join(info);g['dominance']=g.mass/tot
  g['support']=12*g.mass/g.length;g['span']=(g.xmax+25-g.xmin)/g.length
  g['usable']=(g.dominance>=.9)&(g.support>=.25)&(g.span>=.65)&(g.mass>=12)
  g.to_csv(sp+str(m)+'.struct',float_format='%.6g')
  print(sp,m,g.usable.sum(),(g.usable & (g.cross>0)).sum(),flush=True)
  if sp=='O' and m==2:b[['id','s','x','last','y','d','o','n']].to_csv('blocks',index=False,header=False,sep='\t')
