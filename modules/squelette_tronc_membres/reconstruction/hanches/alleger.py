import numpy as np,fast_simplification as fs
M=dict(np.load('/tmp/cp/lisse_h.npz'))
for n in('femur_dx','femur_sn','os_coxae_dx','os_coxae_sn'):
    v,t=M[n+'/v'],M[n+'/t'];w,f=fs.simplify(v.astype('f4'),t.astype('i4'),target_count=280000,agg=3);M[n+'/v'],M[n+'/t'],M[n+'/comble']=w.astype('f4'),f.astype('i4'),np.zeros(len(w),bool);e=np.sort(np.r_[f[:,:2],f[:,1:],f[:,[2,0]]],1);c=np.unique(e,axis=0,return_counts=True)[1];print(n,len(w),len(f),'aretes anormales',(c!=2).sum())
np.savez('/tmp/cp/lisse_h.npz',**M)
