from fractions import Fraction as fr
def hypergeometric_transformations(a, b, c):
    transformations = {
        # u1^(1) to u1^(4)
        'u1(1)': (a, b, c, 'z', 0, 0),
        'u1(2)': (c-a, c-b, c, 'z', 0, c-a-b),
        'u1(3)': (a, c-b, c, 'z/(z-1) ', 0, -a),
        'u1(4)': (c-a, b, c, 'z/(z-1) ', 0, -b),

        # u2^(1) to u2^(4)
        'u2(1)': (a, b, a+b+1-c, '1-z ', 0, 0),
        'u2(2)': (a+1-c, b+1-c, a+b+1-c, '1-z ', 1-c, 0),
        'u2(3)': (a, a+1-c, a+b+1-c, '1-1/z', -a, 0),
        'u2(4)': (b+1-c, b, a+b+1-c, '1-1/z', -b, 0),

        # u3^(1) to u3^(4)
        'u3(1)': (a, a+1-c, a+1-b, '1/z', -a, 0),
        'u3(2)': (1-b, c-b, a+1-b, '1/z', b-c, c-a-b),
        'u3(3)': (a, c-b, a+1-b, '1/(1-z)', 0, -a),
        'u3(4)': (a+1-c, 1-b, a+1-b, '1/(1-z)', 1-c, c-a-1),

        # u4^(1) to u4^(4)
        'u4(1)': (b+1-c, b, b+1-a, '1/z', -b, 0),
        'u4(2)': (1-a, c-a, b+1-a, '1/z', a-c, c-a-b),
        'u4(3)': (b, c-a, b+1-a, '1/(1-z)', 0, -b),
        'u4(4)': (b+1-c, 1-a, b+1-a, '1/(1-z)', 1-c, c-b-1),

        # u5^(1) to u5^(4)
        'u5(1)': (a+1-c, b+1-c, 2-c, 'z', 1-c, 0),
        'u5(2)': (1-a, 1-b, 2-c, 'z', 1-c, c-a-b),
        'u5(3)': (a+1-c, 1-b, 2-c, 'z/(z-1) ', 1-c, c-a-1),
        'u5(4)': (b+1-c, 1-a, 2-c, 'z/(z-1) ', 1-c, c-b-1),

        # u6^(1) to u6^(4)
        'u6(1)': (c-a, c-b, c+1-a-b, '1-z ', 0, c-a-b),
        'u6(2)': (1-a, 1-b, c+1-a-b, '1-z ', 1-c, c-a-b),
        'u6(3)': (c-a, 1-a, c+1-a-b, '1-1/z', a-c, c-a-b),
        'u6(4)': (c-b, 1-b, c+1-a-b, '1-1/z', b-c, c-a-b),
    }

    return transformations


if __name__ == "__main__":
    
    a, b, c = fr(-1,3), fr(-1,3), fr(4,3)
    res = list(hypergeometric_transformations(a, b, c).values())
    res.sort(key=lambda x: x[0] + x[1]/100 + x[2]/10000 + len(x[3])*100 + x[4]/1000000 + x[5]/100000000)
    for term in res:
        r, s, t, fz, p, q = term
        print("2F1(" + str(r) +', '+ str(s) +', '+ str(t) +', '+ fz + ') * ' + "z^" + str(p) + " (1-z)^" + str(q))
        
