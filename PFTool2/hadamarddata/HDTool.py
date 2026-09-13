from fractions import Fraction as fr
from GetHRaw import rawdata
from GetPFRaw import rawdata2
from GetAp import rawdata3

def frtup(t):
    ret = '('
    for i in range(len(t)):
        if i != len(t)-1:
            ret+=str(t[i]) + ', '
        else:
            ret+=str(t[i])
    return ret + ')'

def sqseries(k):
    # (1-z)^k to O(z^6)
    return[1, -k, ((-1 + k)*k)/2, -((-2 + k)*(-1 + k)*k)/6,
           ((-3 + k)*(-2 + k)*(-1 + k)*k)/24, -((-4 + k)*(-3 + k)*(-2 + k)*(-1 + k)*k)/120]

def hypseries(r,s):
    # 2F1(r,s,1;z) to O(z^6)
    return [1, r*s, (r*(1 + r)*s*(1 + s))/4, (r*(1 + r)*(2 + r)*s*(1 + s)*(2 + s))/36, 
   (r*(1 + r)*(2 + r)*(3 + r)*s*(1 + s)*(2 + s)*(3 + s))/576, 
   (r*(1 + r)*(2 + r)*(3 + r)*(4 + r)*s*(1 + s)*(2 + s)*(3 + s)*(4 + s))/14400]

def fseries(k,r,s):
    # (1-z)^k * 2F1(r,s,1;z) to O(z^6)
    s1 = sqseries(k)
    s2 = hypseries(r,s)
    return [sum(s1[i]*s2[j-i] for i in range(j+1)) for j in range(1, 6)]

def generate_all_equivalent_forms(coeffs):
    k1, r1, s1, k2, r2, s2 = coeffs
    
    forms = set()
    
    for i in range(32):
        current_k1, current_r1, current_s1 = k1, r1, s1
        current_k2, current_r2, current_s2 = k2, r2, s2
        
        # 操作1: 反转前三个 (bit 0)
        if i & 1:
            current_k1, current_r1, current_s1 = 1-current_r1-current_s1+current_k1, 1-current_r1, 1-current_s1
        
        # 操作2: 反转后三个 (bit 1)
        if i & 2:
            current_k2, current_r2, current_s2 = 1+current_k2-current_r2-current_s2, 1-current_r2, 1-current_s2
            
        if i & 4:
            current_r1, current_s1 = current_s1, current_r1
        
        if i & 8:
            current_r2, current_s2 = current_s2, current_r2
            
        # 操作3: 交换前后三组 (bit 2)
        if i & 16:
            current_k1, current_r1, current_s1, current_k2, current_r2, current_s2 = \
                current_k2, current_r2, current_s2, current_k1, current_r1, current_s1
        
        forms.add(((current_k1, current_r1, current_s1), (current_k2, current_r2, current_s2)))
    
    return list(forms)

class HD:
    def __init__(self, inraw):
        # Basic infos
        self.tup1, self.tup2, self.info = inraw
        self.tup = self.tup1 + self.tup2
        self.k1, self.r1, self.s1 = self.tup1
        self.k2, self.r2, self.s2 = self.tup2
        
        # First 5 terms of expansion
        self.z51 = tuple(fseries(self.k1, self.r1, self.s1))
        self.z52 = tuple(fseries(self.k2, self.r2, self.s2))
        self.z5 = tuple([self.z51[i]*self.z52[i] for i in range(5)])
        self.z2 = self.z5[1]
        self.z3 = self.z5[2]
        self.z23 = (self.z2, self.z3)
        
        self.tdeg = -1
        self.zdeg = -1
        self.aplst = []
        self.PFO = ""
        
    def __str__(self):
        ou = ''
        ou += '(k1, r1, s1) = ' + frtup(self.tup1)
        ou += ', (k2, r2, s2) = ' + frtup(self.tup2) + '\n'
        ou += 'z2coeff = ' + str(self.z2) + '\n'
        ou += 'z3coeff = ' + str(self.z3) + '\n'
        ou += 'info = ' + self.info + '\n'
        ou += '(tdeg, zdeg) = ' + str((self.tdeg, self.zdeg)) + '\n'
        ou += 'z5series = ' + frtup(self.z5) + '\n'
        ou += 'aplst = ' + str(self.ap) + '\n'
        ou += 'PFO = ' + self.PFOstr + '\n'
        return ou
    
HDlist = []
for rw in rawdata:
    gen = generate_all_equivalent_forms(rw[0] + rw[1])
    HDlist += [HD(g + (rw[2],)) for g in gen]

tupdict = dict()
for hd in HDlist:
    tupdict[hd.tup] = hd
    
z2dict = dict()
for hd in HDlist:
    tp = hd.z2
    if tp in z2dict:
        z2dict[tp].append(hd)
    else:
        z2dict[tp] = [hd]

infodict = dict()
for hd in HDlist:
    info = hd.info
    if info in infodict:
        infodict[info].append(hd)
    else:
        infodict[info] = [hd]

for key2 in z2dict:
    z2dict[key2].sort(key=lambda x: ((abs(x.k1)>=1), (abs(x.k2)>=1), (abs(x.k1)!=0), (abs(x.k2)!=0), abs(x.k1), abs(x.k2)) + x.tup)

for rw in rawdata2:
    lst = z2dict[rw[0]]
    for hd in lst:
        hd.tdeg = rw[1]
        hd.zdeg = rw[2]
        hd.PFOstr = rw[3]
        
for rw in rawdata3:
    lst = z2dict[fr(rw[0])]
    for hd in lst:
        hd.ap = rw[1]

for key2 in z2dict:
    hd = z2dict[key2][0]
degpair = dict()
for rw in rawdata2:
    rw2 = rw[1:3]
    if rw2 in degpair:
        degpair[rw2] += 1
    else:
        degpair[rw2] = 1
degpair = list((rw2, degpair[rw2]) for rw2 in degpair)
degpair.sort()


import json

my_dict = dict()
for key2 in z2dict:
    newdict = dict()
    hd = z2dict[key2][0]
    newkey = str(key2)
    newdict["tdeg"] = hd.tdeg
    newdict["zdeg"] = hd.zdeg
    newdict["ap"] = hd.ap
    newdict["PFO"] = hd.PFOstr
    newdict["info"] = hd.info
    newdict["datum"] = [list(str(x) for x in h.tup) for h in z2dict[key2]]
    my_dict[newkey] = newdict

# 保存为 JSON 文件
with open("data.json", "w", encoding="utf-8") as f:
    json.dump(my_dict, f, ensure_ascii=False, indent=4)

print("字典已保存为 data.json")


'''
for key2 in z2dict:
    hd = z2dict[key2][0]
    if hd.tdeg == 4 and hd.zdeg == 1:
        print(hd)
'''

        
apdict = dict()
for key2 in z2dict:
    hd = z2dict[key2][0]
    a0 = tuple(abs(y) for y in hd.ap)[9:]
    if a0 in apdict:
        apdict[a0].append(hd)
    else:
        apdict[a0] = [hd]


'''
for key in apdict:
    print(len(apdict[key]))
    print(list(x.info for x in apdict[key]))
    print(key)
'''

