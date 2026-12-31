"""Déclare la régularisation des os dans les fiches. declarer_os.py <dépôt> <os avant.npz> <os après.npz>"""
import json,sys,numpy as np
from scipy.spatial import cKDTree as K
R=sys.argv[1]+'/modules/';A,B=np.load(sys.argv[2]),np.load(sys.argv[3]);DE={}
for k in A.files:
    if k.endswith('/v') and not (A[k].shape==B[k].shape and np.abs(A[k]-B[k]).max()<1e-3):d=K(B[k]).query(A[k])[0];DE[k[:-2]]=(float(np.median(d)),float(np.percentile(d,99)),float(d.max()))
C10=tuple(f'costa_{i:02d}' for i in range(1,11));P='Os régularisé'
fr=lambda x:f'{x:.1f}'.replace('.',',')
for m in('thorax_squelette','squelette_tronc_membres','crane'):
    s=json.load(open(R+m+'/structures.json'));vus=[]
    for x in s:
        if x.get('groupe') or 'simplifications' not in x:continue
        n=x['id'];x['simplifications']=[q for q in x.get('simplifications',[]) if not q.startswith((P,'Cartilage redessiné','Extrémité antérieure redessinée'))]
        if n not in DE:continue
        vus.append(n);med,p99,mx=DE[n];e=f'écart à la forme précédente : {fr(med)} mm en médiane, {fr(p99)} mm au plus pour 99 % des points'
        if n.startswith('cartilago_costalis'):x['simplifications'].append('Cartilage redessiné d’un trait : trajet lissé, section ovale régulière choisie ; le relevé n’a servi qu’au trajet'+(' et l’extrémité médiale rejoint le cartilage du dessus' if n[19:21] in('08','09','10') else ''));x['statut']='incertain'
        else:
            x['simplifications'].append(f'{P} à la demande du commanditaire : petites excroissances retirées, petites cavités comblées ; {e}')
            if n.startswith(C10):x['simplifications'].append('Extrémité antérieure redessinée sur 45 mm environ : section ovale régulière choisie, de même taille que celle du cartilage')
    json.dump(s,open(R+m+'/structures.json','w'),ensure_ascii=False,indent=1);open(R+m+'/structures.json','a').write('\n')
    p=R+m+'/incertitudes.json';d=json.load(open(p));L=d if isinstance(d,list) else d['incertitudes'];mod=next(x for x in L if x['id']=='squelette_symetrise');L[:]=[x for x in L if x['id'] not in('os_regularises','cartilages_redessines')]
    y=dict(mod);y.update(id='os_regularises',structures=[n for n in vus if not n.startswith('cartilago')],description='Os régularisés à la demande du commanditaire (31 décembre 2026). Une excroissance ou une cavité est jugée sur sa seule taille, par calcul : de petits reliefs réels, dont les foramens nourriciers, ont pu disparaître. Les seuils sont choisis, sans source. Les mesures et contrôles antérieurs portent sur la forme d’avant.')
    L.append(y)
    if m=='thorax_squelette':
        y=dict(mod);y.update(id='cartilages_redessines',structures=[n for n in vus if n.startswith('cartilago')],description='Cartilages costaux 1 à 10 redessinés (31 décembre 2026) : trajet simplifié, section choisie, sans mesure publiée. Les ponts interchondraux relevés entre les cartilages 6 à 8 ne sont plus représentés. Le huitième s’arrête contre le septième ; chez le sujet, il montait jusqu’au voisinage du processus xiphoïde.');L.append(y)
    json.dump(d,open(p,'w'),ensure_ascii=False,indent=1);open(p,'a').write('\n');print(m,len(vus))
json.dump({k:[round(z,2) for z in v] for k,v in sorted(DE.items())},open(R+'squelette_tronc_membres/reconstruction/regularisation/ecarts.json','w'),indent=0)
q=np.array([v for k,v in DE.items() if not k.startswith('cartilago')]);print('médiane des médianes',np.median(q[:,0]).round(2),'p99 médian',np.median(q[:,1]).round(2),'max',sorted(((round(v[2],1),k) for k,v in DE.items() if not k.endswith('_sn')),reverse=True)[:12])
