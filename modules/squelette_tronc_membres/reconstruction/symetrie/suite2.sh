cd /tmp/mu; V=/tmp/venv/bin/python; set -e
$V -c "
import numpy as np
np.savez('base.npz',**{k:x for k,x in np.load('finis.npz').items() if not k.rsplit('/',1)[0].endswith('_sn')})"
ACT='biceps_brachii|brachialis|brachiorad|flexor_|extensor_|pronator|palmaris|supinator|abductor_poll|anconeus|triceps|rectus_abd' OMP_NUM_THREADS=1 $V ecarter.py base.npz ec4.npz 6 > ec.log 2>&1
$V appliquer.py ec4.npz finis.npz autres_m.npz autres_page_m.npz > ap.log; rm base.npz; $V coller_sym.py finis.npz | grep -v " 0\.[0-2] ->"; $V miroir.py finis.npz finis.json
($V gaines.py autres_m.npz finis.npz > ga.log 2>&1)& ($V gaines.py autres_page_m.npz finis.npz > gap.log 2>&1)& wait
$V miroir.py autres_m.npz; $V miroir.py autres_page_m.npz; $V assembler.py | tail -3
($V portions.py epais.npz /tmp/web/p/reliefs.json portions.npz >/dev/null; cd /tmp/web; timeout 250 $V /home/user/Mod-le-anatomie-3D/visionneuse/preparer.py 4.5 > pre.log 2>&1)& ($V grille.py epais.npz grille.json > gr.log 2>&1)& ($V touche.py finis.npz > to.log)& wait
