"""Derive both GO panels from the complete enrichment tables."""
from analyze import read,O,dump
def select():
 ids=['0030334','0007155','0007160','0006950','0045601','0001525','1901652']
 data={(t,r['program'],r['GO_ID']):r for t in 'bcdef' for r in read(next(O.glob('S10'+t+'_*')))}
 out=[]
 for i,key in enumerate(ids,1):
  for j in range(1,7):
   out.append(dict(panel='1E',row=i,source='S10b',**data['b','P'+str(j),'GO:'+key]))
 for i,t in enumerate('befcd',1):
  out.append(dict(panel='1F',row=i,source='S10'+t,**data[t,'P3','GO:0030334']))
 dump(O/'S10l_plot_data.tsv',out)
if __name__=='__main__':select()
