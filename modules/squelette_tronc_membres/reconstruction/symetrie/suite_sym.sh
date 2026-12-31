cd /tmp/mu; V=/tmp/venv/bin/python; set -e
cp /tmp/sy/neuf/autres_m.npz autres_m.npz; cp /tmp/sy/neuf/autres_page_m.npz autres_page_m.npz; cp finis.npz /tmp/sy/fin_tmp.npz; cp finis.json /tmp/sy/fin_tmp.json
$V integrer.py larges.npz /tmp/sy/fin_tmp.npz autres_m.npz autres_page_m.npz | tail -1; rm /tmp/sy/fin_tmp.*
$V appliquer.py ec4.npz finis.npz autres_m.npz autres_page_m.npz; $V miroir.py finis.npz finis.json
($V gaines.py autres_m.npz finis.npz > ga.log 2>&1)& ($V gaines.py autres_page_m.npz finis.npz > gap.log 2>&1)& wait
$V miroir.py autres_m.npz; $V miroir.py autres_page_m.npz; $V assembler.py | tail -3
