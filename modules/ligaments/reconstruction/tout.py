"""Construit tous les ligaments, côtés droit et gauche ; usage : tout.py dossier"""
import sys,pickle,numpy as np
from lig import *
from reperes import main_rep,pied_rep
import d_genou,d_bassin,d_pied,d_epaule,d_bras,d_main,d_axe,d_crane
def tout():
    J=[]                                                               # (nom, définition, côté, repère)
    def paire(D,rep=None):
        for k,d in D.items():
            for c in('dx','sn'):J.append((k+'_'+c,d,c,rep))
    def seul(D,suf=''):J.extend((k+suf,d,'dx',None) for k,d in D.items())
    for m in(d_genou,d_bassin,d_epaule,d_bras,d_crane):paire(m.D)
    paire(d_pied.D,pied_rep('dx'));paire(d_main.D,main_rep('dx'))
    for m in(d_bassin,d_epaule,d_crane):seul(m.M)
    for c in('dx','sn'):
        for D in(d_bras.bras(c),d_bras.jambe(c),d_main.doigts('manus',c),d_main.doigts('pedis',c)):seul(D,'_'+c)
    k='ligamentum_plantare_interphalangeum_hallucis'                  # à gauche, la phalange distale est tournée : on reporte le relevé de droite
    J[:]=[j for j in J if j[0]!=k+'_sn'];J.append((k+'_sn',d_main.doigts('pedis','dx')[k],'sn',None))
    seul(d_axe.rachis());seul(d_axe.cotes());return J
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp,lig
    J=tout();assert len({j[0] for j in J})==len(J);print(len(J))
    for n in NOMS:os_(n)
    with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as e:R=dict(e.map(lig._f,J,chunksize=6))
    pickle.dump(R,open(sys.argv[1]+'/brut.pkl','wb'))
    for k,x in R.items():
        if x is None:print('ABSENT',k)
    paires=[k[:-3] for k in R if k.endswith('_dx')]
    for k in paires:
        a,b=R[k+'_dx'],R.get(k+'_sn')
        if a is None or b is None:continue
        q=b['long']/a['long'];dl=abs(a['long']-b['long'])
        if (q<.75 or q>1.33) and dl>2.5 or min(a['axe'],b['axe'])<-.8 or max(a['dedans'],b['dedans'])>.25:print(f"{k:60s} dx {a['long']:.0f}/{a['larg']:.0f}/{100*a['dedans']:.0f}%/{a['axe']:.1f}  sn {b['long']:.0f}/{b['larg']:.0f}/{100*b['dedans']:.0f}%/{b['axe']:.1f}")
