"""Quelles pièces (tendons, aponévroses) sont fondues dans chaque muscle ; écrit fondus.json et compris.json."""
from corps import *
import corps
F=set();C={}
for q,(v,a,k) in M.items():
    lu=[]
    def note(n):
        for x in(n,n+'_dx','tendo_'+n+'_dx','tendo_musculi_'+n+'_dx','tendo_'+n):
            if x+'/v' in S:lu.append(x);return S[x+'/v'].astype(float),S[x+'/t']
    corps.PT=note
    vv=np.concatenate([P(x)[0] for x in v])
    for f in a:f(vv)
    if k.get('bandes'):note(k['bandes'])
    if q=='longus_colli':note('musculi_longi_colli')
    lu=sorted(set(lu));F|=set(lu)
    for x in v:
        for y in('musculus_'+x+'_dx','musculi_'+x+'_dx','venter_'+x+'_dx'):
            if y+'/v' in S:C[y]=lu;break
F|={x[:-3]+'_sn' for x in F};json.dump(sorted(F),open('fondus.json','w'),indent=0);json.dump(C,open('compris.json','w'),indent=0);print(len(F),len(C),C['musculus_latissimus_dorsi_dx'],C['musculus_longus_colli_dx'],C.get('musculus_soleus_dx'))
