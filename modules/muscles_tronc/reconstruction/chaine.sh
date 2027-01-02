cd /tmp/mus; V=/tmp/venv/bin/python
$V tr2/fus.py; $V tr2/tendons_p.py; (cd tr2; $V fascias_p.py); $V tendons_tr.py; $V fascias_tr.py
$V tr2/assembler_p.py; $V assembler_tr.py > tr2/a12.log 2>&1; tail -1 tr2/a12.log; grep -E "manifold': [1-9]" tr2/a12.log
echo RAYONS; $V ray14.py; $V tr2/ray12b.py | grep -E "trapez|levator|rhomb|serratus|latiss|pector|subclav|teres_major|thoracolumb"
$V tr2/vtp.py a14/maillages.npz tr2/y8.png tronc ALP lamina,linea,transversalis,erectoris,serrati,aponeurosis,intercost; echo FIN
