# Laurent Series Class
import sympy
q = sympy.Symbol('q')
FF = sympy.Symbol('F')
GG = sympy.Symbol('G')
tt = sympy.Symbol('t')
zz = sympy.Symbol('z')

def formatcoeff(cf, ex, isstart):
    if cf == 0:
        return ''
    st = str(cf)
    if  all(_ in '0123456789/.-' for _ in st) or (
        all(_ in '0123456789/.-e+' for _ in st) and ('e+' in st)):
        if isstart:
            if cf == 1:
                if ex == 0:
                    return '1'
                elif ex == 1:
                    return 'q'
                else:
                    return 'q^' + str(ex)
            elif cf == -1:
                if ex == 0:
                    return '-1'
                elif ex == 1:
                    return '-q'
                else:
                    return '-q^' + str(ex)
            else:
                if ex == 0:
                    return st
                elif ex == 1:
                    return st + '*q'
                else:
                    return st + '*q^' + str(ex)
        else:
            if cf == 1:
                if ex == 0:
                    return ' + 1'
                elif ex == 1:
                    return ' + q'
                else:
                    return ' + q^' + str(ex)
            elif cf == -1:
                if ex == 0:
                    return ' - 1'
                elif ex == 1:
                    return ' - q'
                else:
                    return ' - q^' + str(ex)
            elif cf < 0:
                if ex == 0:
                    return ' - ' + st[1:]
                elif ex == 1:
                    return ' - ' + st[1:] + '*q'
                else:
                    return ' - ' + st[1:] + '*q^' + str(ex)
            else:
                if ex == 0:
                    return ' + ' + st
                elif ex == 1:
                    return ' + ' + st + '*q'
                else:
                    return ' + ' + st + '*q^' + str(ex)
    else:
        if isstart:
            outstr = '(' + st + ')'
        else:
            outstr = ' + (' + st + ')'
        if ex != 0:
            if ex == 1:
                outstr += '*q'
            else:
                outstr += '*q^' + str(ex)
        return outstr
    
class LS:
    # Class of Laurent Series
    # q is the formal variable
    def clr0(self):
        # 0*q^2 + q^3 - 2*q^4 -> q^3 - 2*q^4
        if len(self.seq) > 0:
            a = 0
            l = len(self.seq)
            while a < l-1 and self.seq[a] == 0:
                a += 1
            self.seq = self.seq[a:]
            self.shift += a
        return self
    
    def setprec(self, num):
        # now O(q^(num+1)) precision (with extra 0 if needed)
        self.clr0()
        if len(self.seq)+self.shift < num+1:
            self.seq += [0] * ((num+1) - (len(self.seq)+self.shift))
        if len(self.seq)+self.shift > num+1:
            self.seq = self.seq[:(num+1) - self.shift]
        return self
    
    def qpow(self, num):
        # q -> q^num
        self.clr0()
        newseq = []
        for a in self.seq:
            newseq.append(a)
            newseq += [0] * (num-1)
        return LS(newseq, self.shift * num)
    
    def qmul(self, r):
        # f(q) -> q*f'(q)
        return LS([self.seq[a] * (r ** (self.shift + a)) for a in range(len(self.seq))], self.shift)
    
    def __init__(self, inseq, inshift=0):
        # LS([1,2,3],-1): q^-1 + 2 + 3*q
        self.seq = inseq
        self.shift = inshift
        self.clr0()
        
    def copy(self):
        return LS(self.seq.copy(), self.shift)
    
    def __repr__(self):
        self.clr0()
        if len(self.seq) == 1 and self.seq[0] == 0:
            return "0"
        else:
            outstr = ''
            for a in range(len(self.seq)):
                outstr += formatcoeff(self.seq[a], self.shift+a, a==0)
            return outstr
    
    def __str__(self):
        self.clr0()
        if len(self.seq) == 1 and self.seq[0] == 0:
            return "O(q^" + str(self.shift + 1) + ")"
        else:
            outstr = ''
            for a in range(len(self.seq)):
                outstr += formatcoeff(self.seq[a], self.shift+a, a==0)
            return outstr + " + O(q^" + str(self.shift + len(self.seq)) + ")"
        
    def __add__(self, other):
        if isinstance(other, LS):
            new = LS([], min(self.shift, other.shift))
            if self.shift < other.shift:
                new.seq = self.seq[:other.shift - self.shift]
            else:
                new.seq = other.seq[:-other.shift + self.shift]
            new.seq = new.seq + [self.seq[i-self.shift] + other.seq[i-other.shift]
                        for i in range(max(self.shift, other.shift),
                        min(self.shift + len(self.seq), other.shift + len(other.seq)))]
        else:
            new = self.copy()
            if other == 0:
                return new
            if new.shift > 0:
                new.seq = [other] + [0] * (new.shift - 1) + new.seq
                new.shift = 0
            elif -new.shift < len(new.seq):
                new.seq[-new.shift] += other
        return new.clr0()
    
    def __radd__(self, other):
        return self.__add__(other)
    
    def __pos__(self):
        return self.copy()
    
    def __neg__(self):
        return LS([-x for x in self.seq], self.shift)
    
    def __sub__(self, other):
        return self.__add__(-other)
    
    def __rsub__(self, other):
        return other + self.__neg__()
    
    def __mul__(self, other):
        if isinstance(other, LS):
            newseq = [sum(self.seq[j] * other.seq[i-j] for j in range(i+1))
                      for i in range(min(len(self.seq), len(other.seq)))]
            new = LS(newseq, self.shift + other.shift)
        else:
            if other == 0:
                return 0
            elif other == 1:
                new = self.copy()
            else:
                newseq = [x*other for x in self.seq]
                new = LS(newseq, self.shift)
        return new
    
    def __rmul__(self, other):
        return self.__mul__(other)
    
    def __truediv__(self, other):
        if isinstance(other, LS):
            other.clr0()
            newseq = []
            if len(other.seq) == 0 or other.seq[0] == 0:
                raise ZeroDivisionError
            elif other.seq[0] == 1:
                for a in range(min(len(self.seq), len(other.seq))):
                    newseq.append(self.seq[a]-sum(newseq[i]*other.seq[a-i] for i in range(a)))
            elif other.seq[0] == -1:
                for a in range(min(len(self.seq), len(other.seq))):
                    newseq.append(-self.seq[a]+sum(newseq[i]*other.seq[a-i] for i in range(a)))
            elif isinstance(other.seq[0], int):
                r = 1/sympy.Integer(other.seq[0])
                for a in range(min(len(self.seq), len(other.seq))):
                    newseq.append(r*(self.seq[a]-sum(newseq[i]*other.seq[a-i] for i in range(a))))
            else:
                r = 1/other.seq[0]
                for a in range(min(len(self.seq), len(other.seq))):
                    newseq.append(r*(self.seq[a]-sum(newseq[i]*other.seq[a-i] for i in range(a))))
            new = LS(newseq, self.shift - other.shift)
        else:
            if other == 0:
                raise ZeroDivisionError
            elif other == 1:
                new = self.copy()
            elif other == -1:
                new = -self
            elif isinstance(other, int):
                r = 1/sympy.Integer(other)
                newseq = [x*r for x in self.seq]
                new = LS(newseq, self.shift)
            else:
                r = 1/other
                newseq = [x*r for x in self.seq]
                new = LS(newseq, self.shift)
        return new
    
    def __rtruediv__(self, other):
        if isinstance(other, LS):
            return other.__truediv__(self)
        else:
            if other == 0:
                return 0
            else:
                self.clr0()
                if len(self.seq) == 0 or self.seq[0] == 0:
                    raise ZeroDivisionError
                newseq = []
                if self.seq[0] == 1:
                    newseq = [1]
                    for a in range(1, len(self.seq)):
                        newseq.append(-sum(newseq[i]*self.seq[a-i] for i in range(a)))
                elif self.seq[0] == -1:
                    newseq = [-1]
                    for a in range(1, len(self.seq)):
                        newseq.append(sum(newseq[i]*self.seq[a-i] for i in range(a)))
                elif isinstance(self.seq[0], int):
                    r = -1/sympy.Integer(self.seq[0])
                    newseq = [-r]
                    for a in range(1, len(self.seq)):
                        newseq.append(r*sum(newseq[i]*self.seq[a-i] for i in range(a)))
                else:
                    r = -1/self.seq[0]
                    newseq = [-r]
                    for a in range(1, len(self.seq)):
                        newseq.append(r*sum(newseq[i]*self.seq[a-i] for i in range(a)))
                new = LS(newseq, -self.shift)
        return new * other
    
    def tder(self):
        # f(q) -> q*f'(q)
        return LS([self.seq[a] * (self.shift + a) for a in range(len(self.seq))], self.shift)
    
    def dder(self):
        # f(q) -> f'(q)
        return LS([self.seq[a] * (self.shift + a) for a in range(len(self.seq))], self.shift-1)
    
    def calcalg(self, selfdeg, qdeg, common=True):
        lowestdeg = min(selfdeg * self.shift, 0)
        highestdeg = min(selfdeg * self.shift, 0) + len(self.seq) - 1
        if (selfdeg+1) * (qdeg+1) > len(self.seq) or highestdeg <= 0:
            return (None,)
            raise ValueError("Low Accuracy!")
        onelst = [0] * (highestdeg-lowestdeg+1)
        onelst[-lowestdeg] = 1
        prdlst = [onelst]
        powerseq = self.copy()
        for i in range(1, selfdeg+1):
            prdlst.append([0]*(powerseq.shift - lowestdeg) + powerseq.seq[:highestdeg+1 - powerseq.shift])
            if i < selfdeg:
                powerseq *= self
        seqlst = [prdlst]
        for j in range(1, qdeg+1):
            seqlst.append(list([0] + s[:-1] for s in seqlst[-1]))
        solvelst = list(seqlst[powsum-a][a] for powsum in range(selfdeg+qdeg+1)
                        for a in range(max(0, powsum-qdeg), min(selfdeg, powsum)+1))
        M = sympy.Matrix(solvelst).transpose()
        nullspace = M.nullspace()
        if len(nullspace) == 0:
            return None
        nullvec = nullspace[0]
        counter = 0
        poly = 0
        dic = dict()
        FFrealdeg = 0
        qrealdeg = 0
        r = 1
        if common:
            rn = 0
            rd = 1
            for num in nullvec:
                if num != 0:
                    rn = sympy.gcd(rn, sympy.numer(num))
                    rd = sympy.lcm(rd, sympy.denom(num))
            r = rd/rn
        for powsum in range(selfdeg+qdeg+1):
            for a in range(max(0, powsum-qdeg), min(selfdeg, powsum)+1):
                if nullvec[counter] != 0:
                    poly += (FF ** a) * (q ** (powsum-a)) * (nullvec[counter] * r)
                    dic[(a, powsum-a)] = nullvec[counter] * r
                    FFrealdeg = max(FFrealdeg, a)
                    qrealdeg = max(qrealdeg, powsum-a)
                counter += 1
        return (poly, dic, FFrealdeg, qrealdeg)
    
    def calcdiff(self, tdeg, zdeg, common=True):
        lowestdeg = self.shift
        highestdeg = self.shift + len(self.seq) - 1
        if (tdeg+1) * (zdeg+1) > len(self.seq) or highestdeg <= 0:
            return (None,)
            raise ValueError("Low Accuracy!")
        derlst = []
        derseq = self.copy()
        for i in range(tdeg+1):
            derlst.append([0]*(derseq.shift - lowestdeg) + derseq.seq[:highestdeg+1 - derseq.shift])
            if i < tdeg:
                derseq = derseq.tder()
        seqlst = [derlst]
        for j in range(1, zdeg+1):
            seqlst.append(list([0] + s[:-1] for s in seqlst[-1]))
        solvelst = list(seqlst[powsum-a][a] for powsum in range(tdeg+zdeg+1)
                        for a in range(max(0, powsum-zdeg), min(tdeg, powsum)+1))
        M = sympy.Matrix(solvelst).transpose()
        nullspace = M.nullspace()
        if len(nullspace) == 0:
            return None
        nullvec = nullspace[0]
        counter = 0
        poly = 0
        dic = dict()
        ttrealdeg = 0
        zrealdeg = 0
        r = 1
        if common:
            rn = 0
            rd = 1
            for num in nullvec:
                if num != 0:
                    rn = sympy.gcd(rn, sympy.numer(num))
                    rd = sympy.lcm(rd, sympy.denom(num))
            r = rd/rn
        for powsum in range(tdeg+zdeg+1):
            for a in range(max(0, powsum-zdeg), min(tdeg, powsum)+1):
                if nullvec[counter] != 0:
                    poly += (tt ** a) * (zz ** (powsum-a)) * (nullvec[counter] * r)
                    dic[(a, powsum-a)] = nullvec[counter] * r
                    ttrealdeg = max(ttrealdeg, a)
                    zrealdeg = max(zrealdeg, powsum-a)
                counter += 1
        return (poly, dic, ttrealdeg, zrealdeg)
    
    def calcalg2(self, other, selfdeg, otherdeg, common=True):
        lowestdeg = min(selfdeg * self.shift, 0) + min(otherdeg * other.shift, 0)
        highestdeg = lowestdeg + min(len(self.seq), len(other.seq)) - 1
        if (selfdeg+1) * (otherdeg+1) > min(len(self.seq), len(other.seq)) or highestdeg <= 0:
            return (None,)
            raise ValueError("Low Accuracy!")
        onelst = [0] * (highestdeg-lowestdeg+1)
        onelst[-lowestdeg] = 1
        prdlst = [onelst]
        powerseq = self.copy()
        for i in range(1, selfdeg+1):
            prdlst.append([0]*(powerseq.shift - lowestdeg) + powerseq.seq[:highestdeg+1 - powerseq.shift])
            if i < selfdeg:
                powerseq *= self
        seqlst = [prdlst]
        startseq = other.copy()
        for j in range(1, otherdeg+1):
            powerseq = startseq.copy()
            prdlst = []
            for i in range(selfdeg+1):
                prdlst.append([0]*(powerseq.shift - lowestdeg) + powerseq.seq[:highestdeg+1 - powerseq.shift])
                if i < selfdeg:
                    powerseq *= self
            seqlst.append(prdlst)
            if j < otherdeg:
                startseq *= other
        solvelst = list(seqlst[powsum-a][a] for powsum in range(selfdeg+otherdeg+1)
                        for a in range(max(0, powsum-otherdeg), min(selfdeg, powsum)+1))
        M = sympy.Matrix(solvelst).transpose()
        nullspace = M.nullspace()
        if len(nullspace) == 0:
            return None
        nullvec = nullspace[0]
        counter = 0
        poly = 0
        dic = dict()
        FFrealdeg = 0
        GGrealdeg = 0
        r = 1
        if common:
            rn = 0
            rd = 1
            for num in nullvec:
                if num != 0:
                    rn = sympy.gcd(rn, sympy.numer(num))
                    rd = sympy.lcm(rd, sympy.denom(num))
            r = rd/rn
        for powsum in range(selfdeg+otherdeg+1):
            for a in range(max(0, powsum-otherdeg), min(selfdeg, powsum)+1):
                if nullvec[counter] != 0:
                    poly += (FF ** a) * (GG ** (powsum-a)) * (nullvec[counter]*r)
                    dic[(a, powsum-a)] = nullvec[counter] * r
                    FFrealdeg = max(FFrealdeg, a)
                    GGrealdeg = max(GGrealdeg, powsum-a)
                counter += 1
        return (poly, dic, FFrealdeg, GGrealdeg)
        
if __name__ == "__main__":
    a = LS([1, 2, -4, -24, 8, 304, 448, -3072, -11552, 19136, 191360, 103680, \
-2420992, -6067712, 21895168, 126763008, -61397504, -1900008448, \
-2822207488, 21384081408, 81663733760, -144793395200, -1446360743936, \
-759294590976, 19206473826304, 48492661145600, -180648842690560, \
-1051435579342848, 536583745175552, 16208781386186752, \
24114635484430336], 0)
    print(str(a.calcalg(2,4)[0]).replace('**', '^'))
    print(str(a.calcdiff(1,4)[0]).replace('**', '^'))