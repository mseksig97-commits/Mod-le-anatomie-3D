import numpy as np
from scipy import ndimage as nd
def rempl(a,s):
    a=np.asarray(a,float);w=np.isfinite(a).astype(float);b=np.where(w>0,a,0)
    for q in(s,3*s,9*s):
        n=nd.gaussian_filter(b,q)/np.maximum(nd.gaussian_filter(w,q),1e-9);ok=nd.gaussian_filter(w,q)>.03
        if q==s:out=np.where(ok,n,np.nan);m=ok
        else:out=np.where(m,out,np.where(ok,n,np.nan));m|=ok
    if not m.all():i=nd.distance_transform_edt(~m,return_distances=False,return_indices=True);out=out[tuple(i)]
    return out
