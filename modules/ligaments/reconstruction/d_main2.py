"""Ligaments du poignet absents de la première série (repère local de la main)."""
from d_main import *
def I(a,b,p,w,e,dirn=(0,1,0)):return dict(io=(a,b,p,w,e,dirn))
def interosseux(d,c):
    """court ligament entre faces en regard : autour de chaque point visé, la paire de points la plus proche, propre à chaque côté"""
    a,b,p,w,e,u=d['io'];O,R=main_rep(c);a,b=a[:-2]+c,b[:-2]+c;qa,Na,Ka=surf(a);qb,Nb,Kb=surf(b);x=O+np.array(p,float)@R;u=np.array(u,float)@R
    i=np.array(Ka.query_ball_point(x,max(9,Ka.query(x)[0]+4)),int);g,j=Kb.query(qa[i]);f=(Na[i]*Nb[j]).sum(1)<-.5;i,g,j=i[f],g[f],j[f];M=(qa[i]+qb[j])/2;k0=np.argmin(4*np.abs(g-1.2)+.5*np.linalg.norm(M-x,axis=1));A=[];B=[]
    for s in(-1,0,1):
        k=np.argmin(np.linalg.norm(M-M[k0]-s*w/2*u,axis=1)+3*np.abs(g-1.2)) if s else k0;A.append(qa[i[k]]);B.append(qb[j[k]])
    if np.linalg.norm(A[0]-A[2])<.5*w:return dict(a=[(a,'W',*A[1])],b=[(b,'W',*B[1])],w=.75*w,e=e,fixe=True)   # intervalle trop étroit pour trois points
    return dict(a=[(a,'W',*x) for x in A],b=[(b,'W',*x) for x in B],e=e,fixe=True)
def serie(c):
    """(définitions relevées à droite et reportées, définitions propres au côté)"""
    return {k:d for k,d in D2.items() if 'io' not in d},{k:interosseux(d,c) for k,d in D2.items() if 'io' in d}
D2={
'ligamentum_radiolunatum_breve':L((R,'A',8,25),(Lu,'A',8,19),8,1.2),
'ligamentum_radioscapholunatum':L((R,'A',-1,23),(Lu,'A',1,19),3,1.),
'ligamentum_ulnocapitatum':L((U,'A',20,25),(Ca,'A',3,5),4,1.2),
'ligamentum_ulnotriquetrum':L((U,'A',24,24),(Tr,'A',17,14),4,1.2),
'ligamentum_scaphotriquetrum_dorsale':L((Sc,'P',-8,7),(Tr,'P',17,11),5,1.2),
'ligamentum_scaphotrapeziotrapezoideum_pars_trapezia':L((Sc,'A',-13,5),(Tm,'A',-17,0),5,1.2),
'ligamentum_scaphotrapeziotrapezoideum_pars_trapezoidea':L((Sc,'A',-7,3),(Td,'A',-6,-3),4,1.2),
'ligamentum_triquetrohamatum':L((Tr,'A',15,6),(Ha,'A',11,0),4,1.2),
'ligamentum_pisotriquetrum_radiale':dict(a=[(Pi,'N',16,-8,6)],b=[(Tr,'N',13,-5,8)],w=4,e=1.),
'ligamentum_pisotriquetrum_ulnare':dict(a=[(Pi,'N',25,-8,6)],b=[(Tr,'N',22,-2,8)],w=4,e=1.),
'ligamentum_scapholunatum_interosseum':I(Sc,Lu,(-1,-4,20),8,1.),
'ligamentum_lunotriquetrum_interosseum':I(Lu,Tr,(12,-4,17.5),6,1.),
'ligamentum_trapeziotrapezoideum_interosseum':I(Tm,Td,(-13,-7.5,-5),4,1.),
'ligamentum_trapezoideocapitatum_interosseum':I(Td,Ca,(-7,-3,-4),4,1.),
'ligamentum_capitohamatum_interosseum':I(Ca,Ha,(5,-2,-6),4,1.5),
'ligamentum_metacarpale_interosseum_2':I(M[2],M[3],(-10,-2,-19),5,1.5),
'ligamentum_metacarpale_interosseum_3':I(M[3],M[4],(2.5,-1,-20),5,1.5),
'ligamentum_metacarpale_interosseum_4':I(M[4],M[5],(14,-1,-20),5,1.5),
}
