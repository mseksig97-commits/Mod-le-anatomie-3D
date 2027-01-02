"""Ajoute les ligaments du genou et du poignet (nouveaux.py) à la série principale ; usage : fusion.py <brut.pkl> <nouveaux.pkl> <sortie.pkl>"""
import sys,pickle
R=pickle.load(open(sys.argv[1],'rb'));R.update(pickle.load(open(sys.argv[2],'rb')));pickle.dump(R,open(sys.argv[3],'wb'));print(len(R))
