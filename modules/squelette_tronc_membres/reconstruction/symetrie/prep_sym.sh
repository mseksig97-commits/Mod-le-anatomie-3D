cd /tmp/mu; V=/tmp/venv/bin/python; set -e
$V -c "
import numpy as np,json
d={}
for i in range(3):d.update(np.load(f'/tmp/sy/neuf/m{i}.npz'))
np.savez('finis.npz',**d)"
cp finis_sym.json finis.json; $V miroir.py finis.npz finis.json
cp /tmp/sy/neuf/autres_m.npz autres_m.npz; cp /tmp/sy/neuf/autres_page_m.npz autres_page_m.npz
$V larges.py finis.npz larges.npz > la.log 2>&1; grep "cm3" la.log | head -3
$V integrer.py larges.npz finis.npz autres_m.npz autres_page_m.npz; $V miroir.py finis.npz finis.json
$V -c "
import numpy as np
C={k:x for k,x in np.load('epais.npz').items() if 0};C.update({k:x for k,x in np.load('finis.npz').items() if not k.rsplit('/',1)[0].endswith('_sn')});np.savez('base.npz',**C);print(len(C)//4)"
