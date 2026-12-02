"""Evaluate only perturbed fixtures, using the accepted fixed witness data.

No original verifier is imported or executed. The center score and protocol
legality are accepted inputs, not audit targets.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
P0 = F(27456000,34486157)
U0 = F(1,3)

def project(vector):
    norm = sum(v*v for v in vector)
    return [[x*y/norm for y in vector] for x in vector]

def flip(vector):
    return vector[2:] + vector[:2]

def contraction_coefficients():
    q0 = list(map(F,[80,-33,0,0]))
    q1 = list(map(F,[0,0,33,80]))
    u = [F(2289,6161),F(5720,6161)]
    v = [F(-15336,16705),F(6623,16705)]
    ni = [[F(0) for _ in range(2)] for _ in range(2)]
    nf = [[F(0) for _ in range(2)] for _ in range(2)]
    for sign in [1,-1]:
        avec = [73*x+sign*75*y for x,y in zip(q0,q1)]
        bvec = u + [sign*x for x in v]
        for branch in [0,1]:
            av = avec if branch == 0 else flip(avec)
            bv = bvec if branch == 0 else flip(bvec)
            A, B = project(av), project(bv)
            for r in range(2):
                for s in range(2):
                    for a in range(2):
                        for b in range(2):
                            ni[r][s] += A[2*a+s][2*a+r]*B[2*b+s][2*b+r]
                            nf[r][s] += A[2*b+s][2*a+r]*B[2*a+s][2*b+r]
    return ni,nf

NI,NF = contraction_coefficients()

def quadratic(matrix, alpha, beta):
    return matrix[0][0]*alpha*alpha + (matrix[0][1]+matrix[1][0])*alpha*beta + matrix[1][1]*beta*beta

def values(p,u):
    alpha,beta=(1-u*u)/(1+u*u),2*u/(1+u*u)
    a,b=(4*p-3)/6,(3-2*p)/6
    score=2*p-1-2*(a*quadratic(NI,alpha,beta)+b*quadratic(NF,alpha,beta))
    r=2*alpha*beta
    radicand=b*b*r*r+a*a*(1-r*r)
    return score,radicand,alpha,beta

def decimal(f):
    return Decimal(f.numerator)/Decimal(f.denominator)

def certificate(p,u):
    assert (p,u)!=(P0,U0), 'Original point deliberately not re-evaluated'
    score,q,alpha,beta=values(p,u)
    z=score-2*p/3
    strict = z>0 and z*z>4*q
    with localcontext() as ctx:
        ctx.prec=70
        benchmark=decimal(2*p/3)+2*decimal(q).sqrt()
        gap=decimal(score)-benchmark
        # A decimal display is not a certificate. This rational floor is.
        floor=F(int(gap*Decimal(10**12))-1,10**12)
        certify=score-2*p/3-floor
        assert not strict or (floor>0 and certify>0 and certify*certify>4*q)
        return {'p':str(p),'u':str(u),'alpha':str(alpha),'beta':str(beta),
                'score_exact':str(score),'oneway_rational_part':str(2*p/3),
                'oneway_radicand':str(q),'strict_gain':strict,
                'squared_comparison':str(z*z-4*q),
                'gap_display':str(gap),'certified_gain_floor':str(floor) if strict else None}

def main():
    results=[]
    for dp in [F(-1,10000),F(0),F(1,10000)]:
        for du in [F(-1,10000),F(0),F(1,10000)]:
            if dp or du:
                result=certificate(P0+dp,U0+du)
                results.append(result)
                print(f'dp={dp} du={du} strict={result["strict_gain"]} gap={result["gap_display"][:20]}')
    output={'center_score_recomputed':False,
            'parameterization':'alpha=(1-u^2)/(1+u^2), beta=2u/(1+u^2)',
            'negative_trace_identity_coefficients':[[str(x) for x in row] for row in NI],
            'negative_trace_swap_coefficients':[[str(x) for x in row] for row in NF],
            'points':results}
    (ROOT/'nearby-points.json').write_text(json.dumps(output,indent=2),encoding='utf-8')

if __name__=='__main__':
    main()
