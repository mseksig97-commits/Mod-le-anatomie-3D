"""Met les fiches du dépôt en accord avec le squelette symétrique : pièces retirées, ajoutées, renommées, et déclarations."""
import json,re,glob,csv,copy,numpy as np
R='/home/user/Mod-le-anatomie-3D/modules/';ids=set()
for f in ['/tmp/ep/lisse.npz']+[f'/tmp/fb/a{i}/maillages.npz' for i in(5,6,7,8,9)]+['/tmp/mu/epais.npz']:ids|={k[:-2] for k in np.load(f).files if k.endswith('/v')}
fus={json.dumps(0)} and set(json.load(open('/tmp/mu/fondus.json')))
D='Pièce symétrisée : position et forme moyennes entre le côté droit et le miroir du gauche, puis côté gauche égal au miroir du droit. Ce n’est plus l’anatomie exacte du sujet'
D2='Pièce entraînée par calcul avec les os (symétrie, cinq vertèbres lombaires, posture) ; côté gauche égal au miroir du droit'
P1='Posture calculée : os tourné autour des articulations pour la position anatomique'
BR=re.compile('humerus|ulna|radius|os_(scaph|lunat|triq|pisi|trapez|capit|hamat|metacarpi)|manus|sesamoideum_(pollicis|indicis)|talus|calcaneus|os_navi|os_cunei|os_cuboi|metatarsi|pedis|hallucis|femur|tibia|fibula|patella')
def cote(o,a,b):
    t=json.dumps(o,ensure_ascii=False);x={'dx':('dx','droit','droite'),'sn':('sn','gauche','gauche')}
    t=re.sub(rf'_{a}\b',f'_{b}',t).replace(f'({a})',f'({b})').replace('côté '+x[a][1],'côté '+x[b][1]).replace('côté '+x[a][2],'côté '+x[b][1]);return json.loads(t)
for f in sorted(glob.glob(R+'*/structures.json')):
    m=f.split('/')[-2];s=json.load(open(f));n0=len(s);S={x['id']:x for x in s};out=[]
    vieux=re.compile(r'l5_l6(_|$)|lumbalis_6$|phalanx_media_distalis_pedis_5')
    for x in s:
        i=x['id']
        if vieux.search(i):continue
        if 'l6_s1' in i:x=json.loads(json.dumps(x,ensure_ascii=False).replace('l6_s1','l5_s1').replace('L6','L5').replace('lumbalis_6','lumbalis_5').replace('sixième vertèbre lomb','cinquième vertèbre lomb'));i=x['id']
        if 'pedis_5' in i and i not in ids and i not in fus:
            print(m,'retiré',i);continue
        out.append(x)
    I={x['id'] for x in out}
    for x in list(out):
        i=x['id']
        if x.get('groupe'):continue
        for a,b in(('dx','sn'),('sn','dx')):
            j=i[:-2]+b
            if i.endswith('_'+a) and j not in I and (j in ids or i in fus and not j in I and 0):
                y=cote(copy.deepcopy(x),a,b);y['simplifications']=y.get('simplifications',[])+['Pièce absente ou différente de ce côté chez le sujet : reprise du côté opposé, en miroir'];y['statut']='extrapole' if y['statut']!='incertain' else 'incertain';out.insert(out.index(x)+1,y);I.add(j);print(m,'ajouté',j)
    os_=m in('crane','thorax_squelette','squelette_tronc_membres')
    for x in out:
        if x.get('groupe') or x['id'] not in ids:continue
        L=[q for q in x['simplifications'] if not q.startswith(('Pièce symétrisée','Pièce entraînée','Posture calculée'))]
        L.append(D if os_ else D2)
        if os_ and BR.search(x['id']):L.append(P1)
        x['simplifications']=L
    json.dump(out,open(f,'w'),ensure_ascii=False,indent=1);open(f,'a').write('\n')
    ok={x['id'] for x in out}
    # incertitudes, variations : références à des pièces disparues
    for g in('incertitudes.json','variations.json'):
        p=R+m+'/'+g;d=json.load(open(p));L=d if isinstance(d,list) else d.get('incertitudes',d.get('variations'))
        for u in L:
            k='structures' if 'structures' in u else None
            if k:
                q=[re.sub('l6_s1','l5_s1',z) for z in u[k]];q=[re.sub('lumbalis_6','lumbalis_5',z) for z in q];v=[]
                [v.append(z) for z in q if z in ok and z not in v];perdu=len(q)-len(v)
                if not v and q:v=[next(iter(ok))] if 0 else v
                u[k]=v
        if g=='incertitudes.json':
            L[:]=[u for u in L if u['id'] not in('squelette_symetrise',)];tous=[x['id'] for x in out if x['id'] in ids]
            L.append({"id":"squelette_symetrise","structures":tous,"description":"Modèle symétrisé à la demande du commanditaire (31 décembre 2026). Os : moyenne de forme et de position entre le côté droit et le miroir du gauche, gauche égal au miroir du droit ; humérus, avant-bras et main repris du seul côté droit. Une des six vertèbres de type lombal du sujet, la troisième, est retirée et le bassin remonte de 36 mm. Membres supérieurs tournés en position anatomique (coudes étendus, avant-bras en supination, doigts allongés), pieds à plat, jambes écartées de 2,5 degrés. Les parties molles suivent par calcul ; les pièces fibreuses médianes gardent une asymétrie de 2 mm au plus.","impact":"Ce module ne décrit plus l’anatomie du sujet et ne doit pas servir à la mesurer. Les mesures et contrôles antérieurs à cette date portent sur le modèle d’avant.","bloquante":True,"etat":"ouverte","resolution":None})
        json.dump(d,open(p,'w'),ensure_ascii=False,indent=1);open(p,'a').write('\n')
    print(m,n0,'->',len(out))
# table des ligaments
p=R+'ligaments/reconstruction/dimensions.csv';r=list(csv.reader(open(p)));I=ids;o=[r[0]];vu={x[0] for x in r}
for x in r[1:]:
    if re.search('l5_l6',x[0]):continue
    x=[z.replace('l6_s1','l5_s1').replace('lumbalis_6','lumbalis_5') for z in x]
    if x[0] in I:o.append(x)
    for a,b in(('dx','sn'),('sn','dx')):
        if x[0].endswith('_'+a) and x[0][:-2]+b not in vu and x[0][:-2]+b in I:o.append([re.sub(f'_{a}$','_'+b,z) for z in x])
csv.writer(open(p,'w'),lineterminator='\n').writerows(o);print('dimensions',len(r),len(o))
T=set()
for f in glob.glob(R+'*/structures.json'):T|={x['id'] for x in json.load(open(f)) if not x.get('groupe')}
print('sans fiche',ids-T,'sans maillage',len(T-ids-fus),list(T-ids-fus)[:9])
