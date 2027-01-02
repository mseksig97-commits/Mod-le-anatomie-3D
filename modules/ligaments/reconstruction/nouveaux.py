"""Construit les ligaments ajoutés du genou et du poignet ; usage : nouveaux.py <disques_menisques.npz> <sortie.pkl> [vue]"""
import sys,pickle,menisques;menisques.charger(sys.argv[1])
from lig import *
from vue import rendre,planche
import d_genou2,d_main2
from reperes import main_rep
R={}
for c in('dx','sn'):
    print('==',c)
    R.update({k+'_'+c:x for k,x in faire(d_genou2.D,c).items()});s,p=d_main2.serie(c);R.update({k+'_'+c:x for k,x in {**faire(s,c,main_rep('dx')),**faire(p)}.items()})
pickle.dump(R,open(sys.argv[2],'wb'))
if len(sys.argv)>3:
    C=[(.35,.75,.95),(.98,.55,.45),(.55,.88,.45),(.85,.55,.95),(.98,.80,.25)]
    for c in('dx','sn'):
        G=[k+'_'+c for k in d_genou2.D if k+'_'+c in R];W=[k+'_'+c for k in d_main2.D2 if k+'_'+c in R]
        O=[os_(n+'_'+c) for n in('femur','tibia','fibula','patella')];MN=[os_(n+'_'+c) for n in('meniscus_medialis','meniscus_lateralis')];m=lambda S:([(R[k]['v'],R[k]['t']) for k in S],[C[i%5] for i in range(len(S))])
        lo,hi=[-128,-50,-1330],[-32,72,-1230]
        if c=='sn':x=O[0][0][O[0][0][:,2]<-1240];y=os_('femur_dx')[0];y=y[y[:,2]<-1240];s=x.min(0)-y.min(0);lo,hi=[x[:,0].min()-8,lo[1]+s[1],lo[2]+s[2]],[x[:,0].max()+8,hi[1]+s[1],hi[2]+s[2]]
        g,cg=m(G);col=[(.90,.83,.68)]*4+[(.75,.75,.78)]*2+cg
        planche([rendre(O+MN+g,q,lo,hi,.17,None,10,col) for q in 'AP'+('L' if c=='dx' else 'R')]+[rendre(O[1:3]+MN+g,'S',lo,hi,.17,None,10,col[1:3]+col[4:])],f'g2_{c}.png',2)
        B=[os_(b[:-2]+c) for b in ['radius_dx','ulna_dx',Sc,Lu,Tr,Pi,Tm,Td,Ca,Ha]+M[1:]] if 0 else [os_(b[:-2]+c) for b in ['radius_dx','ulna_dx']+['os_'+x+'_dx' for x in('scaphoideum','lunatum','triquetrum','pisiforme','trapezium','trapezoideum','capitatum','hamatum')]+[f'os_metacarpi_{i}_dx' for i in range(1,6)]]
        w,cw=m(W);planche([rendre(B+w,q,[-32,-28,-28],[32,28,36],.085,main_rep(c),5,[(.90,.83,.68)]*len(B)+cw) for q in 'AP'],f'm2_{c}.png',2)
