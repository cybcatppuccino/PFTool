import PFTool
import sympy
t = PFTool.t
z = PFTool.z
op = PFTool.PFO(-27*(t+1)*(t+2)* z**3 + t**2)
#print(op.monodromy_origin_test(sympy.Integer(1)/4))
pts = sympy.solve(op.discriminant, z, cubics=True, quartics=True, quintics=True)
print(pts)
print(op.monodromy_only_pt(pts[2],pr=True))