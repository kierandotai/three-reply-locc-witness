"""Exact scalar check for a newly derived, search-free two-reply bound.

No Cycle 56 code is read, imported, or executed. This script checks the
arithmetic after the independent argument in TWO-REPLY-DERIVATION.md.
"""
from fractions import Fraction as F
from pathlib import Path
import json

p=F(27456000,34486157)
a,b=(4*p-3)/6,(3-2*p)/6
upper=2*p-1+2*b*F(16,25)
q=b*b*F(24,25)**2+a*a*F(7,25)**2
delta=upper-2*p/3
assert a>0 and b>0 and upper==F(769560587,862153925)
assert delta>0 and 4*q-delta*delta>0
assert F(17,12)**2>2 and F(17,12)-1<F(1,2)
result={'binary_upper_bound':str(upper),'binary_upper_display':float(upper),
        'oneway_rational_part':str(2*p/3),'oneway_radicand':str(q),
        'strict_comparison_4Q_minus_delta_squared':str(4*q-delta*delta),
        'comparison_passed':True,'cycle56_code_used':False,
        'numerical_optimization_performed':False}
Path(__file__).with_name('binary-bound.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result))
