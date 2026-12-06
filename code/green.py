# Check g = G_R(0,0) - G_R(0,h)^2/G_R(h,h) (mean visits to 0 before exiting radius R or hitting h)
# against a direct solve with h removed, and the potential-kernel asymptotics behind g ~ (2/pi)[logR - log^2(R/|h|)/logR].
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, math, sys
def green_cols(R, kill=None, cols=()):
    pts=[(i,j) for i in range(-R,R+1) for j in range(-R,R+1) if i*i+j*j<R*R and (i,j)!=kill]
    idx={p:k for k,p in enumerate(pts)}; n=len(pts)
    rows=[];cs=[];vals=[]
    for p,k in idx.items():
        rows.append(k);cs.append(k);vals.append(1.0)
        for d in ((1,0),(-1,0),(0,1),(0,-1)):
            q=(p[0]+d[0],p[1]+d[1])
            if q in idx: rows.append(k);cs.append(idx[q]);vals.append(-0.25)
    A=sp.csc_matrix((vals,(rows,cs)),shape=(n,n)); lu=spl.splu(A)
    out={}
    for c in cols:
        e=np.zeros(n); e[idx[c]]=1.0; x=lu.solve(e)   # A symmetric: G(.,c)
        out[c]=(x,idx)
    return out
gam=0.5772156649; k0=(2*gam+math.log(8))/math.pi  # a(z)=(2/pi)log|z|+k0+o(1)
for R,hx in [(80,4),(80,16),(160,8),(160,32)]:
    h=(hx,0)
    o=green_cols(R,None,[(0,0),h]); x0,idx=o[(0,0)]; xh,_=o[h]
    G00=x0[idx[(0,0)]]; G0h=x0[idx[h]]; Ghh=xh[idx[h]]
    g_formula=G00-G0h**2/Ghh
    o2=green_cols(R,h,[(0,0)]); x2,idx2=o2[(0,0)]; g_direct=x2[idx2[(0,0)]]
    asym=(2/math.pi)*(math.log(R)-math.log(R/hx)**2/math.log(R))
    print("R=%d |h|=%d  G00=%.4f (2/pi)logR+k0=%.4f  G0h=%.4f (2/pi)log(R/h)=%.4f  g_formula=%.6f g_direct=%.6f  leading=%.4f"%(
        R,hx,G00,(2/math.pi)*math.log(R)+k0,G0h,(2/math.pi)*math.log(R/hx),g_formula,g_direct,asym))
