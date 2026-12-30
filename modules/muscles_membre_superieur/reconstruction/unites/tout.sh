cd /tmp/mu
G='^(quadriceps|triceps_surae|triceps_brachii|gluteus_max|latiss|trapez|obliquus_ext|adductor_mag|pectoralis_major|serratus_ant)'
/tmp/venv/bin/python corps.py $2 '^(?!quadriceps|triceps_surae|triceps_brachii|gluteus_max|latiss|trapez|obliquus_ext|adductor_mag|pectoralis_major|serratus_ant)' $1 4 > $1.log 2>&1
/tmp/venv/bin/python corps.py $2 $G $1 2 >> $1.log 2>&1
echo FINI >> $1.log
