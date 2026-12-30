"""Pièces non refaites (fascias, intercostaux, visage) : la gauche reçoit la forme de la droite, portée par les os."""
from corps import *
from concurrent.futures import ThreadPoolExecutor
F=set(json.load(open('fondus.json')))
faits={next(y for y in('musculus_'+n+'_dx','musculi_'+n+'_dx','venter_'+n+'_dx') if y+'/v' in S) for q,(v,a,k) in M.items() for n in v if 'intersec' not in n}
MODU={}
for m_,r_ in dict(muscles_membre_superieur='avb hum cein tronc',muscles_tronc_epaule='tronc cein hum',muscles_tronc='tronc',muscles_membre_inferieur='tronc jambe',muscles_tete_cou='tete tronc cein').items():
    for s_ in json.load(open('/home/user/Mod-le-anatomie-3D/modules/'+m_+'/structures.json')):MODU[s_['id']]=r_.split()
def REGM(k):return MODU[k[:-2]]
def un(src):
    O={}
    for k in src:
        if not k.endswith('_dx/v') or k[:-2] in F|faits:continue
        if k[:-2] not in MODU:continue
        g=k[:-5]+'_sn'
        if g+'/v' not in src:print('sans gauche',k);continue
        v=src[k].astype(float);ok=REGM(k);di={b:cKDTree(v[::5]).query(BV[b][::10])[0].min() for b in OSD if region(b) in ok};L=[b for b in di if di[b]<30] or [b for b in di if di[b]<70]
        w=reporter(v,L,locale=10.,loin=[b for b in di if di[b]<150]);O[g+'/v']=w.astype('f4');O[g+'/t']=src[k[:-2]+'/t'][:,::-1]
        if k[:-2]+'/comble' in src:O[g+'/comble']=src[k[:-2]+'/comble']
        e=cKDTree(src[g+'/v']).query(w[::9])[0];O_.append((float(np.median(e)),float(np.percentile(e,95)),g))
    return O
O_=[]
for i in map(int,sys.argv[1:]):
    A=dict(np.load(f'/tmp/mus/a{i}/maillages.npz'));np.savez(f'port_a{i}.npz',**un(A));N_=dict(np.load(f'/tmp/mus/nappes{i}.npz'));np.savez(f'port_n{i}.npz',**un(N_))
O_.sort(reverse=True);print(len(O_));[print('%.1f %.1f %s'%x) for x in O_[:14]]
