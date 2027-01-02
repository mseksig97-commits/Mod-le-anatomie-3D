import numpy as np,collections
def grille(v,t):
    """retrouve la grille (m rangées, k colonnes en boucle) d'un solide ; None sinon"""
    a=sorted(map(int,t[0]));
    for k in sorted({a[2]-a[1],a[2]-a[0],a[1]-a[0],a[2]-1}):
        for c in(2,0):
            if k>3 and (len(v)-c)%k==0 and len(v)//k>1:
                m=(len(v)-c)//k;s={tuple(sorted(x)) for x in t[:: max(1,len(t)//200)].tolist()};i=0;ok=0
                for x in s:
                    y=[q for q in x if q<m*k];r={q//k for q in y}
                    if len(y)<3 or max(r)-min(r)<=1:ok+=1
                if ok>=.98*len(s):return m,k,c
    return None
if __name__=='__main__':
    for i in(5,6,7,8,9):
        Z=np.load(f'm{i}-avant.npz');C=collections.Counter();no=[]
        for x in Z.files:
            if x.endswith('/v'):
                n=x[:-2];g=grille(Z[x],Z[n+'/t']);C['ok' if g else 'non']+=1
                if not g:no.append((n,Z[n+'/t'][0].tolist(),len(Z[x])))
        print(i,C,no[:12]);n=[x[:-2] for x in Z.files if x.endswith('/v')][0];print(n,grille(Z[n+'/v'],Z[n+'/t']))
