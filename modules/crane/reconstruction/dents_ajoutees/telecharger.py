"""Télécharge des fichiers choisis de l'archive STS-Tooth sans charger les 30 Go : lit cd.json (table de l'archive).

Lit et écrit dans le dossier de travail donné par la variable TRAVAIL (par défaut le dossier courant).
"""
import os
B = os.environ.get("TRAVAIL", ".")
import json,struct,zlib,sys;
import re,subprocess
from concurrent.futures import ThreadPoolExecutor
P=2147483648
def rg(part,a,b):return subprocess.run(['curl','-sL','-m','200','-r',f'{a}-{b}',f'https://zenodo.org/api/records/10597292/files/SD-Tooth.zip.{part:03d}/content'],capture_output=True).stdout
def rd(a,n):
    o=b''
    while n:
        p=a//P;k=min(n,P-a%P);x=rg(p+1,a%P,a%P+k-1);x=x if len(x)==k else rg(p+1,a%P,a%P+k-1)
        x=x if len(x)==k else rg(p+1,a%P,a%P+k-1);assert len(x)==k;o+=x;a+=k;n-=k
    return o
def get(e):
    n,us,cs,off,m=e;h=rd(off,30);nl,xl=struct.unpack('<HH',h[26:30]);d=rd(off+30+nl+xl,cs)
    d=zlib.decompress(d,-15) if m==8 else d;assert len(d)==us;f=B+'/'+n.split('/')[-1];open(f,'wb').write(d);return f,us
L=[e for e in json.load(open(B+'/cd.json')) if re.search(sys.argv[1],e[0]) and e[1]]
with ThreadPoolExecutor(3) as p:print(list(p.map(get,L)))
