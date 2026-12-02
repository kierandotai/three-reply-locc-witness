"""Exact Bernstein certificate for a two-parameter rectangle, not a grid claim."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sympy as s
from nearby import NI,NF,P0,U0,certificate

ROOT=Path(__file__).resolve().parent
p,u,x,y=s.symbols('p u x y')
alpha,beta=(1-u*u)/(1+u*u),2*u/(1+u*u)
a,b=(4*p-3)/6,(3-2*p)/6
def rat(f): return s.Rational(f.numerator,f.denominator)
def quad(M): return rat(M[0][0])*alpha**2+rat(M[0][1]+M[1][0])*alpha*beta+rat(M[1][1])*beta**2
L=2*p-1-2*(a*quad(NI)+b*quad(NF))
r=2*alpha*beta
Q=b*b*r*r+a*a*(1-r*r)
floor=s.Rational(7,10**7)
Z=L-2*p/3-floor
G=Z**2-4*Q
plo,phi=P0-F(1,10000),P0+F(1,10000)
ulo,uhi=U0-F(1,10000),U0+F(1,10000)

def bernstein(expr,label):
    num,den=s.fraction(s.cancel(expr))
    den_poly=s.Poly(den,p,u)
    # Denominator contains only nonnegative powers with positive coefficients;
    # its constant is positive, so it stays strictly positive on u>0.
    assert all(v>0 for v in den_poly.coeffs()) and den.subs({p:0,u:0})>0
    transformed=s.Poly(s.expand(num.subs({p:rat(plo)+(rat(phi)-rat(plo))*x,
                                          u:rat(ulo)+(rat(uhi)-rat(ulo))*y})),x,y)
    m,n=transformed.degree(x),transformed.degree(y)
    powers=transformed.as_dict()
    coeffs=[]
    for k in range(m+1):
        for ell in range(n+1):
            value=sum(c*s.Rational(comb(k,i),comb(m,i))*s.Rational(comb(ell,j),comb(n,j))
                      for (i,j),c in powers.items() if i<=k and j<=ell)
            coeffs.append({'i':k,'j':ell,'value':str(value)})
    minimum=min(s.Rational(z['value']) for z in coeffs)
    assert minimum>0,(label,minimum)
    return {'label':label,'degrees':[m,n],'numerator':str(num),'denominator':str(den),
            'minimum_bernstein_coefficient':str(minimum),'coefficients':coeffs,
            'all_coefficients_strictly_positive':True}

def main():
    proofs=[bernstein(Z,'L - 2p/3 - 7e-7 > 0'),
            bernstein(G,'(L - 2p/3 - 7e-7)^2 - 4Q > 0')]
    amin=(1-uhi*uhi)/(1+uhi*uhi)
    amax=(1-ulo*ulo)/(1+ulo*ulo)
    bmin=2*ulo/(1+ulo*ulo)
    rlower=2*amin*bmin
    binary_upper=2*phi-1+2*((3-2*plo)/6)*amax*amax
    oneway_lower=2*plo/3+2*((3-2*phi)/6)*rlower
    assert binary_upper<oneway_lower
    output={'p_interval':[str(plo),str(phi)],'u_interval':[str(ulo),str(uhi)],
            'half_widths':['1/10000','1/10000'],
            'uniform_strict_gain_floor':'7/10000000',
            'center_score_recomputed':False,
            'proof_method':'Strictly positive exact Bernstein coefficients on the entire rectangle',
            'proofs':proofs,'two_reply_upper_entire_rectangle':str(binary_upper),
            'oneway_lower_entire_rectangle':str(oneway_lower),
            'binary_still_excluded_on_rectangle':True}
    (ROOT/'region-certificate.json').write_text(json.dumps(output,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in output.items() if k!='proofs'}))
    print('Bernstein certificates:',[(v['degrees'],v['all_coefficients_strictly_positive']) for v in proofs])

if __name__=='__main__': main()
