"""Met à jour les fiches des cinq modules de muscles après la réunion muscle + tendon et la symétrie.
Usage : fiches_unites.py <dépôt> <corps.json des volumes> <fondus.json> <compris.json>. Repart de la version validée avant ce travail (0c0b5b7)."""
import json,subprocess,sys
from pathlib import Path
D=Path(sys.argv[1]);VOL,FON,COM=(json.load(open(x)) for x in sys.argv[2:5]);FON=set(FON);BASE='0c0b5b7'
MO=('muscles_membre_superieur','muscles_tronc_epaule','muscles_membre_inferieur','muscles_tronc','muscles_tete_cou')
lire=lambda m,f:json.loads(subprocess.check_output(['git','-C',D,'show',f'{BASE}:modules/{m}/{f}']))
def ecrire(m,f,x):
    s=subprocess.check_output(['git','-C',D,'show',f'{BASE}:modules/{m}/{f}']).decode();ind=len(s.split('\n')[1])-len(s.split('\n')[1].lstrip());(D/'modules'/m/f).write_text(json.dumps(x,ensure_ascii=False,indent=ind or None)+'\n')
INV={}
for a,l in COM.items():
    for x in l:
        for c in('_dx','_sn'):INV.setdefault(x[:-3]+c,[]).append(a[:-3]+c)
TOUT={m:lire(m,'structures.json') for m in MO};NOM={s['id']:s for m in MO for s in TOUT[m]}
min1=lambda s:s[0].lower()+s[1:]
COURS={'muscles_tronc_epaule':'Cours universitaires d’anatomie du dos, du thorax et de l’abdomen','muscles_tronc':'Cours universitaires d’anatomie du dos, du thorax et de l’abdomen','muscles_membre_inferieur':'Cours universitaires d’anatomie de la fesse, de la cuisse, de la jambe et du pied'}
MIL={'diaphragma','centrum_tendineum_diaphragmatis','musculi_constrictores_pharyngis','musculi_geniohyoidei','musculi_linguae','musculus_orbicularis_oris','linea_alba','galea_aponeurotica','lamina_superficialis_fasciae_cervicalis','lamina_prevertebralis_fasciae_cervicalis'}
total=0
for m in MO:
    ids=set();ref=[];rep=[];out=[]
    for s in TOUT[m]:
        i=s['id']
        if i in FON:continue
        out.append(s)
        if s.get('groupe'):continue
        ids.add(i);sn=i.endswith('_sn')
        if i in VOL:
            ref.append(i);c=[k[:-3]+i[-3:] for k in COM[i[:-3]+'_dx']]
            if c:s['justification']+=' La pièce comprend : '+', '.join(min1(NOM[k]['terme_francais'].split(', côté')[0]) for k in c)+'.'
            s['simplifications']=[x for x in s['simplifications'] if 'attaches non représentées' not in x and 'coupé' not in x.lower() or 'coupe' in x and 'coupé ' not in x.lower()]+['Muscle et tendon en une seule pièce ; extrémités du ventre prolongées par calcul jusqu’à l’os','Étendue de la partie tendineuse à la surface du muscle choisie, non mesurée','Écart de 0,5 mm entre muscles voisins, choisi']
            s['geometrie']['methode']='Ventre relevé sur les coupes anatomiques, prolongé par calcul jusqu’à ses insertions' if not sn else 'Pièce du côté droit reportée sur les os gauches, os par os, puis raccordée aux os gauches par le même calcul'
            for x in s['mesures']:
                if x['nom'].startswith('Volume'):x['nom']='Volume du ventre relevé sur les coupes'+(' du côté gauche, avant le report du côté droit' if sn else '');x['valeur_modele']=None
            s['mesures'].append(dict(nom='Volume de la pièce, tendon compris',valeur=VOL[i],unite='cm³',dispersion=None,effectif=1,statut='extrapole',sources=['nlm_vhp_cryosections'],justification='Mesuré sur ce modèle'+(' ; forme reportée du côté droit' if sn else ''),valeur_modele=VOL[i]))
            if sn:s['statut']='extrapole'
        elif sn:rep.append(i);s['statut']='extrapole';s['geometrie']['methode']='Pièce du côté droit reportée sur les os gauches, os par os';s['simplifications'].append('Forme du côté gauche reprise du côté droit');s['mesures']=[dict(x,nom=x['nom']+', relevé à gauche avant le report',valeur_modele=None) for x in s['mesures']]
    # un regroupement vidé de ses pièces disparaît
    while True:
        par={s.get('parent') for s in out};n=[s for s in out if not s.get('groupe') or s['id'] in par]
        if len(n)==len(out):break
        out=n
    total+=len(ids);ecrire(m,'structures.json',out);tous=ids|{s['id'] for s in out}
    U=lire(m,'incertitudes.json');L=U if isinstance(U,list) else U['incertitudes'];N=[]
    for u in L:
        u['structures']=[x for x in u['structures'] if x in tous]
        if u['id'].startswith('asymetr'):u['etat']='levee';u['resolution']='Depuis le 30 décembre 2026, chaque muscle gauche est le report du muscle droit : le modèle ne montre plus cet écart, qui reste sans explication.'
        if u['id']=='cote_gauche_reporte':continue
        if u['structures']:N.append(u)
    inc=lambda i,st,d,imp:N.append(dict(id=i,structures=sorted(st),description=d,impact=imp,bloquante=False,etat='ouverte',resolution=None))
    g=[i for i in ref if i.endswith('_sn')]+rep
    if g:inc('cote_gauche_symetrique',g,'Le côté gauche est le report du côté droit, os par os. Il ne montre plus ce qui se voit à gauche sur les coupes du sujet.','Différences réelles entre les deux côtés effacées.')
    inc('extremites_prolongees',ref,'Les extrémités du ventre, coupées avant l’os au relevé, sont prolongées par calcul jusqu’à l’insertion décrite dans les sources.','Contour exact de l’insertion et forme du passage au tendon non observés.')
    inc('partie_tendineuse_choisie',ref,'Longueur du tendon et de l’aponévrose à la surface du muscle choisie d’après les descriptions, sans mesure publiée. Fibres calculées de l’origine à la terminaison, non observées.','Limite entre chair et tendon indicative ; ne pas mesurer une longueur de fibre ou un angle de pennation sur ce modèle.')
    ecrire(m,'incertitudes.json',N if isinstance(U,list) else dict(U,incertitudes=N))
    for f in('variations.json','sources.json'):
        X=lire(m,f);Y=X if isinstance(X,list) else next(v for v in X.values() if isinstance(v,list))
        for y in Y:
            for c in('structures','structures_concernees'):
                if y.get(c):y[c]=sorted({j for i in y[c] for j in INV.get(i,[i]) if j in tous})   # un tendon fondu renvoie à son muscle
        if f=='variations.json':Y[:]=[y for y in Y if y.get('structures')]
        elif m in COURS:
            Y.append(dict(id='cours_complementaires',reference=COURS[m]+'.',acces='Documents fournis pour le projet, non redistribués',doi=None,pmid=None,lecture='page',fiabilite='moyenne',structures_concernees=ref,donnees_exploitables='Tableaux des origines et terminaisons des muscles',limites='Supports d’enseignement sans références',licence='Droits réservés ; ni texte ni figure repris',reutilisation='interdite',cohorte=None))
            for s in out:
                if s['id'] in ref:s['sources']=s['sources'][:-1]+['cours_complementaires']+s['sources'][-1:]
            ecrire(m,'structures.json',out)
        ecrire(m,f,X)
    print(m,len(ids),'refaits',len(ref),'reportés',len(rep))
print('pièces de muscles',total)
