cd /tmp/mus/co; V=/tmp/venv/bin/python
$V mailler_c.py > mc.log; $V tendons_c.py > tc.log; $V lames_c.py > lc.log; grep platysma lc.log
$V - <<'P'
import numpy as np
a=dict(np.load('/tmp/mus/ventres_tr.npz'));p=np.load('/tmp/mus/ventres_c.npz')
for n in('trapezius','levator_scapulae','rhomboideus_major_et_minor'):
    for c in('dx','sn'):
        for s in('/v','/t'):a[f'{n}_{c}{s}']=p[f'musculus_{n}_{c}{s}']
np.savez('/tmp/mus/ventres_tr.npz',**a)
P
$V fascias_tr2.py; $V assembler_c.py; sed 's#a14/maillages#a15/maillages#' ../ray14.py > ../ray15.py; cd ..; $V ray15.py
