"""Range la grille de contrôle et la fiche de paramètres dans chaque module. grille_modules.py <dépôt>"""
import json,re,sys
from pathlib import Path
R=Path(sys.argv[1])/'modules';G=json.load(open('/tmp/mu/grille.json'));MA=json.load(open('/tmp/mu/masse.json'));FI=json.load(open('/tmp/mu/finis.json'))
NAP='obliquus_(ext|int)ernus_abd|transversus_abd|latissimus|trapezius|serratus|rhomboid|pectoralis_major';EP='obliquus_(ext|int)ernus_abd|latissimus|trapezius|serratus_ant|rhomboid|pectoralis_major|rectus_abdominis'
F=[('rectus_femoris','vastus'),('biceps_femoris',),('triceps_brachii',),('gastrocnemius','soleus','plantaris')];fa=lambda n:next((i for i,c in enumerate(F) if any(x in n for x in c)),n)
T=0
for d in sorted(R.glob('muscles_*')):
    s={x['id']:x for x in json.loads((d/'structures.json').read_text())};O=[];P=[]
    for n,g in G.items():
        if n not in s:continue
        n2=n[:-3]+('_sn' if n.endswith('_dx') else '_dx');cm=[c for c in g['collisions_muscles'] if fa(c[0])!=fa(n)];com=[c for c in g['collisions_muscles'] if fa(c[0])==fa(n)]
        O.append(dict(id=n,maillage=dict(statut='mesure',**{k:g[k] for k in('aretes_ouvertes','aretes_non_varietes','aretes_mal_orientees','faces_dupliquees','faces_nulles','auto_intersections','normales_vers_exterieur','morceaux')}),
          volume=dict(statut='estime' if n in FI else 'non_valide',cm3=g['volume_cm3'],note='Volume idéalisé, non comparé à une segmentation d’homme musclé' if n in FI else 'Aucune comparaison'),
          symetrie=dict(statut='mesure',ecart_volume_gauche_droite_pct=round((G[n[:-3]+'_sn']['volume_cm3']/G[n[:-3]+'_dx']['volume_cm3']-1)*100) if n2 in G and n[-3:] in('_dx','_sn') and G[n[:-3]+'_dx']['volume_cm3'] else None),
          collisions_os=dict(statut='mesure',plus_de_0_5_mm=[dict(piece=a,profondeur_mm=b,points_pct=c) for a,b,c in g['collisions_os']]),
          collisions_muscles=dict(statut='mesure',plus_de_0_5_mm=[dict(piece=a,profondeur_mm=b,points_pct=c) for a,b,c in cm],tendon_commun=[a for a,b,c in com]),
          origines_et_terminaisons=dict(statut='estime',note='Os touchés comparés aux descriptions ; étendue des surfaces non validée'),morphologie=dict(statut='non_valide',note='Contours idéalisés, non comparés à des coupes d’homme musclé'),architecture=dict(statut='estime',note='Direction des fibres calculée')))
        if n in MA:
            a=re.search(NAP,n) is not None
            if re.search('obliquus_(ext|int)ernus_abd|transversus_abd',n):P.append(dict(id=n,famille='nappe refaite',construction='larges.py : limites calculées sur les os et d’après des descriptions, épaisseur égale à la médiane du relevé',facteur_de_volume_vise=None,volume_final_cm3=FI[n],ecart_aux_voisins_mm=.5,statut_de_validation='non_valide'));continue
            P.append(dict(id=n,famille='nappe' if a else 'masse',lissage=dict(le_long_des_fibres_mm=150 if a else 'le plus petit de 120 et 0,6 fois la diagonale',en_travers_mm='30 à 60' if a else '1,3 fois l’épaisseur, 4 à 60'),facteur_de_volume_vise=MA[n][1],croissance='épaisseur' if re.search(EP,n) else 'en travers des fibres',volume_final_cm3=FI[n],ecart_aux_voisins_mm=.5,statut_de_validation='non_valide'))
    (d/'grille-controle.json').write_text(json.dumps(dict(seuil_de_collision_mm=.5,methode='modules/muscles_membre_superieur/reconstruction/unites/grille.py',statuts='mesure, estime, non_valide',muscles=O),ensure_ascii=False,indent=1)+'\n')
    (d/'parametres-muscles.json').write_text(json.dumps(dict(methode='modules/muscles_membre_superieur/reconstruction/unites/README.md',muscles=P),ensure_ascii=False,indent=1)+'\n')
    L=[x for x in O];mx=lambda k:max([y['profondeur_mm'] for x in L for y in x[k]['plus_de_0_5_mm'] if 'alveolaris' not in y['piece']] or [0]);nb=sum(len(x['collisions_muscles']['plus_de_0_5_mm']) for x in L);un=sum(y['profondeur_mm']>1 for x in L for y in x['collisions_muscles']['plus_de_0_5_mm']);sy=sorted((x['symetrie']['ecart_volume_gauche_droite_pct'] or 0,x['id']) for x in L)
    print(d.name,len(O),len(P),'os max',mx('collisions_os'),'muscles',nb,'>1mm',un,'max',mx('collisions_muscles'),'auto-inter',sum(x['maillage']['auto_intersections']>0 for x in L),'sym',sy[0],sy[-1])
