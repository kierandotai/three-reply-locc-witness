# Independent numeric spot-check of the reach map: fixed three-reply protocol vs one-way formula
# at changed prior p and pair strength lam (helper pair sqrt(1-lam)|00> + sqrt(lam)|11>).
import numpy as np
from scipy.optimize import minimize, brentq
psi = np.array([0,1,-1,0])/np.sqrt(2); Pm = np.outer(psi,psi); Pp = np.eye(4)-Pm
def Yop(p, lam):
    F = (p/3)*Pp - (1-p)*Pm
    chi = np.array([np.sqrt(1-lam),0,0,np.sqrt(lam)]); X = np.outer(chi,chi)
    return np.einsum('abcd,efgh->aebfcgdh', F.reshape(2,2,2,2), X.reshape(2,2,2,2)).reshape(4,4,4,4)
def proj(x): x=np.array(x,float); return np.outer(x,x)/x.dot(x)
perm=[2,3,0,1]
def flip(A): return A[np.ix_(perm,perm)]
q0=np.array([80,-33,0,0.]); q1=np.array([0,0,33,80.]); u=np.array([2289,5720])/6161; v=np.array([-15336,6623])/16705
E0=proj(q0)+proj(q1); Mp=proj(np.r_[u,v]); Mm=proj(np.r_[u,-v]); Np_=proj(73*q0+75*q1); Nm=proj(73*q0-75*q1)
def score(p, lam):
    Y = Yop(p, lam); tr = lambda A,B: np.einsum('ibjc,ji,cb->', Y, A, B)
    neg = tr(Np_,Mp)+tr(Nm,Mm)+tr(flip(Np_),flip(Mp))+tr(flip(Nm),flip(Mm))
    return (2*p-1) - 2*neg
def oneway(p, lam):
    a=(4*p-3)/6; b=(3-2*p)/6; r=2*np.sqrt(lam*(1-lam))
    return 2*p/3 + 2*np.sqrt(b*b*r*r + a*a*(1-r*r))
gain = lambda p,lam: score(p,lam)-oneway(p,lam)
p0=27456000/34486157
print("gain at original fixture      %.6e" % gain(p0,0.36))
res = minimize(lambda x: -gain(x[0],x[1]), [0.7925,0.3483], method='Nelder-Mead', options={'xatol':1e-12,'fatol':1e-20})
print("my peak at (p,lam)=(%.7f, %.7f) gain %.8e   | report: (0.7925214, 0.3483154) 8.0975757e-07" % (res.x[0],res.x[1],-res.fun))
print("section lam=0.36, p roots     %.10f %.10f | report 0.7941000736 0.7982519248" % (brentq(lambda p: gain(p,0.36),0.79,p0), brentq(lambda p: gain(p,0.36),p0,0.80)))
print("section p=p0, lam roots       %.10f %.10f | report 0.3535720284 0.3658190035" % (brentq(lambda l: gain(p0,l),0.34,0.36), brentq(lambda l: gain(p0,l),0.36,0.38)))
# projection extremes: max/min p and lam on the zero-gain contour, by scanning
ps=np.linspace(0.775,0.815,801); ls=np.linspace(0.295,0.40,1051); G=np.array([[gain(p,l) for l in ls] for p in ps]); pos=np.argwhere(G>0)
print("grid: p range with gain>0     %.4f..%.4f | report 0.7821..0.8110" % (ps[pos[:,0].min()], ps[pos[:,0].max()]))
print("grid: lam range with gain>0   %.4f..%.4f | report 0.3043..0.3941" % (ls[pos[:,1].min()], ls[pos[:,1].max()]))
# is the positive set one piece on this grid, and is anything positive on a coarse scan of the whole domain?
from scipy.ndimage import label
print("connected pieces on fine grid", label(G>0)[1])
PS=np.linspace(0.01,0.99,197); LS=np.linspace(0.005,0.5,199); GG=np.array([[gain(p,l) for l in LS] for p in PS]); w=np.argwhere(GG>1e-12)
print("coarse whole-domain scan: positive cells lie in p %.3f..%.3f, lam %.3f..%.3f" % (PS[w[:,0].min()],PS[w[:,0].max()],LS[w[:,1].min()],LS[w[:,1].max()]) if len(w) else "coarse scan: none")
# one-way formula off-centre: numeric search at the reported peak and at a far corner
def ow_search(p, lam, starts=25, seed=0):
    Y=Yop(p,lam); rng=np.random.default_rng(seed); best=-1
    def val(x,n=6):
        W=(x[:4*n]+1j*x[4*n:]).reshape(n,4); w_,U=np.linalg.eigh(W.conj().T@W)
        if w_.min()<1e-12: return 0.0
        V=W@(U*w_**-0.5)@U.conj().T; R=np.einsum('kj,ibjc,ki->kbc',V,Y,V.conj()); R=(R+R.conj().transpose(0,2,1))/2
        return -np.abs(np.linalg.eigvalsh(R)).sum()
    for _ in range(starts):
        r=minimize(val,rng.normal(size=48),method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-16,'gtol':1e-11}); best=max(best,-r.fun)
    return best
for (p,l) in [(0.7925214340,0.3483153640),(0.7821236873,0.33),(0.8109970586,0.37),(0.60,0.20)]:
    print("one-way at (%.4f,%.4f): search %.12f  formula %.12f  diff %+.1e" % (p,l,ow_search(p,l),oneway(p,l),ow_search(p,l)-oneway(p,l)))
