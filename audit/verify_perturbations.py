"""Cross-check only the new nearby points by direct product-vector overlaps.

This does not import nearby.py, region.py or the original branch's verifiers.
The accepted original center is deliberately excluded.
"""
from fractions import Fraction as F
from pathlib import Path
import json

root=Path(__file__).resolve().parent
points=json.loads((root/'nearby-points.json').read_text())['points']
q0=[80,-33,0,0]
q1=[0,0,33,80]
bob_u=[F(2289,6161),F(5720,6161)]
bob_v=[F(-15336,16705),F(6623,16705)]
checks=[]
for point in points:
    p,u=F(point['p']),F(point['u'])
    assert (p,u)!=(F(27456000,34486157),F(1,3))
    alpha,beta=(1-u*u)/(1+u*u),2*u/(1+u*u)
    a,b=(4*p-3)/6,(3-2*p)/6
    negative_trace=F(0)
    for sign in [1,-1]:
        av=[F(73*x+sign*75*y) for x,y in zip(q0,q1)]
        bv=bob_u+[sign*x for x in bob_v]
        for branch in [0,1]:
            x=av if branch==0 else av[2:]+av[:2]
            y=bv if branch==0 else bv[2:]+bv[:2]
            W=[[alpha*x[2*i]*y[2*j]+beta*x[2*i+1]*y[2*j+1]
                for j in range(2)] for i in range(2)]
            identity=sum(W[i][j]**2 for i in range(2) for j in range(2))
            swap=sum(W[i][j]*W[j][i] for i in range(2) for j in range(2))
            negative_trace+=(a*identity+b*swap)/(sum(t*t for t in x)*sum(t*t for t in y))
    score=2*p-1-2*negative_trace
    assert score==F(point['score_exact'])
    q=b*b*(2*alpha*beta)**2+a*a*(1-(2*alpha*beta)**2)
    floor=F(point['certified_gain_floor'])
    z=score-2*p/3-floor
    assert floor>0 and z>0 and z*z>4*q
    checks.append({'p':str(p),'u':str(u),'exact_score_agrees':True,
                   'rational_gain_floor_passes':True})
result={'original_center_tested':False,'points_checked':len(checks),'checks':checks}
(root/'nearby-crosscheck.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({'original_center_tested':False,'new_points_crosschecked':len(checks),
                  'all_exact_scores_and_gain_floors_agree':True}))
