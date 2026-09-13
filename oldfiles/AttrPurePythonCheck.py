'''
(2, '', '4.31', 'This is operator "4.31" from ...') (64*z - 1)**2*(108*z - 1)**2
(3, '60', '4.26', 'Sporadic YY-Operator') (16*z - 1)**2*(108*z - 1)**2
'''

import AESZ
import PFTool
import sympy
import mpmath
from LLL import reduction



def LLLtest(mat):
    ls = list((mat ** -1) * mpmath.matrix([[1], [0], [0], [0]]))
    tpj = 2 * mpmath.pi * mpmath.j
    vals = [mpmath.zeta(3), tpj ** 3, tpj ** 2, tpj ** 1]
    tol = 10**(12 - mpmath.mp.dps)
    ls2 = [mpmath.re(ls[0]*vals[0]), mpmath.re(ls[0]*vals[1]), mpmath.re(ls[1]*vals[2]), mpmath.re(ls[2]*vals[3]), mpmath.re(ls[3]), \
        mpmath.im(ls[0]*vals[0]), mpmath.im(ls[0]*vals[1]), mpmath.im(ls[1]*vals[2]), mpmath.im(ls[2]*vals[3]), mpmath.im(ls[3])]
    ls3 = []
    for _ in ls2:
        if abs(_) > tol:
            ls3.append(_)
    l = len(ls3)
    llllst = [[int(a==b) + int(ls3[a] * 10**(mpmath.mp.dps - 12)) * int(b==l) for b in range(l+1)] for a in range(l)]
    return ls2, reduction(llllst)




# PFO100STR = "t^4 - z * (73*t^4+98*t^3+77*t^2+28*t+4) + z^2 * (520*t^4-1040*t^3-2904*t^2-2048*t-480) + 2^6 * z^3 * (65*t^4+390*t^3+417*t^2+180*t+28) - 2^9 * z^4 * (73*t^4+194*t^3+221*t^2+124*t+28)+2^15 * z^5 * (t+1)^4"

# num = 214
# num = 89
# num = 359
# num = 439
# num = 190
num = 175
# num = 3
# num = 371
# num = 175
# num = 38
# num = 207

pfo = AESZ.AESZ(num).pfo

# z0 = sympy.Integer(-1)/20
# z0 = -sympy.Integer(1)/400
# z0 = sympy.Integer(1)/36
# z0 = sympy.Integer(1)/512
# z0 = -sympy.Integer(1)
z0 = sympy.Integer(1)/-7
# z0 = sympy.Integer(1)/8
# z0 = -sympy.Integer(1)/768
# z0 = sympy.Integer(33) - 8 * sympy.sqrt(17)
# z0 = sympy.Integer(-1)/1048576
# z0 = sympy.Integer(-1)/5832

# mat = pfo.eval_Wronskian0(z0, pr=True)
mat = pfo.eval_Wronskian1(z0, pr=True)
print(PFTool.mptomma(mat**-1))
rst1, rst2 = LLLtest(mat)
print(rst1, rst2)

print("------")

val = pfo.attrval_MUM(200, z0)
idt = mpmath.identify(val, [], tol=10**-30)
print(val, idt)

print("------")

# pfo = PFTool.PFO(PFO100STR)
# z0 = sympy.Integer(1)/8

# print(AESZ.AESZ(num), pfo.calclocalexp())
# print(pfo.calclocalexp())
m, _, r1, r2, r3 = pfo.eval_attr_LLL(z0, pr=True)
print(z0, PFTool.mptomma(m), r1, r2, r3)



