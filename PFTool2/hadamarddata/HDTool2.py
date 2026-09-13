from fractions import Fraction as fr
#from GetHRaw import rawdata
from GetHRaw import rawdata12
#from GetPFRaw import rawdata2
from GetPFRaw import rawdata22
#from GetAp import rawdata3
from GetAp21 import rawdata321
from GetAp22 import rawdata322
from GetPFMore import results2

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

pr = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, \
73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, \
151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]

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
        self.z23 = str(self.z2) + ', ' + str(self.z3)
        
        self.tdeg = -1
        self.zdeg = -1
        self.ap = []
        self.PFOstr = ""
        self.oldlabel = ""
        self.ind = []
        self.disc = ""
        
    def __str__(self):
        ou = ''
        ou += '(k1, r1, s1) = ' + frtup(self.tup1)
        ou += ', (k2, r2, s2) = ' + frtup(self.tup2) + '\n'
        ou += 'z2, z3 = ' + self.z23 + '\n'
        ou += 'info = ' + self.info + '\n'
        ou += 'oldlabel = ' + self.oldlabel + '\n'
        ou += '(tdeg, zdeg) = ' + str((self.tdeg, self.zdeg)) + '\n'
        ou += 'ind = ' + str(self.ind) + '\n'
        ou += 'disc = ' + self.disc + '\n'
        ou += 'z5series = ' + frtup(self.z5) + '\n'
        ou += 'aplst = ' + str(self.ap) + '\n'
        ou += 'PFO = ' + self.PFOstr + '\n'
        return ou


z2apdict = dict()
z2ap2dict = dict()
for raw in rawdata321:
    pair = raw[0]
    ap = raw[-1]
    if pair not in z2apdict:
        z2apdict[pair] = ap
    else:
        if z2apdict[pair] != ap:
            1/0
for raw in rawdata322:
    pair = raw[0]
    ap = raw[-1]
    if pair not in z2ap2dict:
        z2ap2dict[pair] = ap
    else:
        if z2ap2dict[pair] != ap:
            1/0


HDlist = []
tupdict = dict()
for raw in rawdata12:
    hd = HD(raw)
    z23 = hd.z23
    if z23 in z2apdict and hd.tup not in tupdict:
        ap = z2apdict
        gen = generate_all_equivalent_forms(raw[0] + raw[1])
        new = [HD(g + ("mul1",)) for g in gen]
        for n in new:
            n.ap = z2apdict[z23]
            tupdict[n.tup] = n
        HDlist += new
    if z23 in z2ap2dict and hd.tup not in tupdict:
        gen = generate_all_equivalent_forms(raw[0] + raw[1])
        new = [HD(g + ("mul2",)) for g in gen]
        lst = z2ap2dict[z23].copy()
        for j in range(44):
            p = pr[j]
            lst[j] = (lst[j] * ((p*p+1)//2)) % (p*p)
            if lst[j] > ((p*p)//2):
                lst[j] -= p*p
        for n in new:
            n.ap = lst
            tupdict[n.tup] = n
        HDlist += new

HDlist.sort(key=lambda x: ((abs(x.k1)!=0), (abs(x.k2)!=0), abs(x.k1), abs(x.k2)) + x.tup)
z2dict = dict()
for hd in HDlist:
    if hd.z23 not in z2dict:
        z2dict[hd.z23] = [hd]
    else:
        z2dict[hd.z23].append(hd)
for key2 in z2dict:
    z2dict[key2].sort(key=lambda x: ((abs(x.k1)!=0), (abs(x.k2)!=0), abs(x.k1), abs(x.k2)) + x.tup)

for term in results2:
    z2,z3,tdeg,zdeg,pf,ind,disc = term
    key2 = str(z2) + ', ' + str(z3)
    for hd in z2dict[key2]:
        hd.tdeg, hd.zdeg, hd.PFOstr, hd.ind, hd.disc = tdeg, zdeg, pf, ind, disc
for term in rawdata22:
    z2,z3,tdeg,zdeg,pf = term
    key2 = str(z2) + ', ' + str(z3)
    for hd in z2dict[key2]:
        hd.PFOstr = pf

apdict = dict()
apdict3 = dict()
degpair = dict()
for key2 in z2dict:
    hd = z2dict[key2][0]
    a0 = tuple(abs(y) for y in hd.ap)[9:]
    # a73, a97, a193
    a1 = (abs(hd.ap[18]), abs(hd.ap[22]), abs(hd.ap[41]))
    rw2 = (hd.tdeg,hd.zdeg)
    if a0 in apdict:
        apdict[a0].append(hd)
    else:
        apdict[a0] = [hd]
    if a1 in apdict3:
        apdict3[a1].append(hd)
    else:
        apdict3[a1] = [hd]
    if rw2 in degpair:
        degpair[rw2] += 1
    else:
        degpair[rw2] = 1
        
degpair = list((rw2, degpair[rw2]) for rw2 in degpair)
degpair.sort()


from GetHRaw import rawdata
for rw in rawdata:
    hd = HD(rw)
    if hd.z23 in z2dict:
        for x in z2dict[hd.z23]:
            x.oldlabel = rw[2]

for key2 in z2dict:
    hd = z2dict[key2][0]
    ap = hd.ap
    
    allzero = True
    for i in range(9, len(ap)):
        if ap[i] != 0:
            allzero = False
            break
    if allzero:
        for x in z2dict[key2]:
            x.oldlabel = '0'
            
    allone = True
    for i in range(9, len(ap)):
        if abs(ap[i]) != 1:
            allone = False
            break
    if allone:
        for x in z2dict[key2]:
            x.oldlabel = '1'
            
    allppm = True
    for i in range(9, len(ap)):
        if abs(abs(ap[i])-pr[i]) != 1:
            allppm = False
            break
    if allppm:
        for x in z2dict[key2]:
            x.oldlabel = 'p+-1'
            
    if hd.oldlabel == '':
        if (abs(hd.ap[18]), abs(hd.ap[22]), abs(hd.ap[41])) == (46, 2, 382):
            for x in z2dict[key2]:
                x.oldlabel = '12.3.c.a'
    
    if hd.oldlabel == '':
        if (abs(hd.ap[18]), abs(hd.ap[22]), abs(hd.ap[41])) == (97, 167, 143):
            for x in z2dict[key2]:
                x.oldlabel = '27.3.b.a'
    
    if hd.oldlabel == '':
        if (abs(hd.ap[18]), abs(hd.ap[22]), abs(hd.ap[41])) == (2628, 4656, 18528):
            for x in z2dict[key2]:
                x.oldlabel = 'p/2'
    
    if hd.oldlabel == '':
        if (abs(hd.ap[18]), abs(hd.ap[22]), abs(hd.ap[41])) == (2664, 4704, 18624):
            for x in z2dict[key2]:
                x.oldlabel = '1/2'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (110, -130, 190):
            for x in z2dict[key2]:
                x.oldlabel = '16.3.c.a'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (-110, 130, 190):
            for x in z2dict[key2]:
                x.oldlabel = '36.3.d.a'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (-981, 962, 2197):
            for x in z2dict[key2]:
                x.oldlabel = '200.4.a.f'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (-763, 1246, 3067):
            for x in z2dict[key2]:
                x.oldlabel = '25.4.a.b'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (632, 1456, -2608):
            for x in z2dict[key2]:
                x.oldlabel = '50.4.a.d'
                
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (219, -291, 579):
            for x in z2dict[key2]:
                x.oldlabel = 'p*(1or3)D'
    
    if hd.oldlabel == '':
        if (hd.ap[18], hd.ap[22], hd.ap[41]) == (292, 388, 772):
            for x in z2dict[key2]:
                x.oldlabel = 'p*(1or4)A'
                
    if hd.oldlabel == '':
        print(hd.info, hd.ap[18], hd.ap[22], hd.ap[41], hd.tup, hd.ap)
        print()
        


for key2 in z2dict:
    hd = z2dict[key2][0]
    a0 = tuple(abs(x) for x in hd.ap)[9:]
    s1 = (190, 430, 0, 0, 295, 0, 360, 0, 0, 753, 0, 0, 850, 391, 597, 0, 0, 254, 862, 0, 0, 750, 0, 1677, 0, 1564, 0, 0, 4263, 0, 3104, 0, 957, 1007, 0)
    s2 = (0, 202, 298, 0, 0, 322, 0, 202, 0, 418, 0, 678, 82, 1122, 0, 0, 1614, 0, 542, 0, 2118, 486, 1286, 0, 0, 0, 1346, 0, 0, 2790, 0, 0, 1058, 0, 0)
    s3 = (386, 0, 34, 0, 0, 0, 280, 586, 0, 161, 440, 0, 0, 721, 0, 532, 0, 1294, 0, 1807, 0, 0, 476, 0, 449, 1820, 1828, 0, 0, 0, 2800, 0, 3221, 0, 3689)
    s4 = (310, 410, 0, 0, 410, 0, 30, 0, 0, 630, 0, 0, 326, 110, 1098, 0, 0, 370, 1490, 0, 0, 570, 0, 2010, 0, 1790, 0, 0, 750, 0, 442, 0, 5070, 1910, 0)
    s5 = (226, 45, 452, 216, 207, 342, 422, 332, 180, 26, 512, 594, 315, 1054, 279, 8, 882, 1622, 567, 592, 954, 477, 2564, 369, 2440, 2554, 820, 972, 621, 558, 1070, 288, 1342, 711, 872)
    s6 = (254, 21, 52, 48, 99, 330, 538, 884, 396, 218, 520, 246, 405, 1154, 309, 128, 738, 1190, 231, 2536, 1146, 363, 380, 795, 2432, 614, 1852, 1068, 879, 270, 1982, 1344, 2302, 2187, 1600)
    s7 = (92, 102, 222, 240, 76, 306, 636, 414, 312, 138, 48, 294, 582, 238, 1468, 744, 438, 740, 302, 1248, 1746, 1734, 2274, 1788, 360, 2300, 1194, 1656, 3948, 1578, 1412, 2784, 1614, 684, 3048)
    s8 = (362, 47, 228, 204, 173, 150, 466, 204, 528, 330, 612, 282, 755, 594, 277, 1284, 678, 390, 383, 2388, 198, 55, 732, 967, 1092, 578, 2532, 324, 1669, 1902, 1854, 672, 1262, 2147, 4308)
    
    s91 = (214, 472, 0, 0, 572, 0, 830, 0, 0, 1098, 0, 0, 176, 594, 1940, 0, 0, 1746, 1328, 0, 0, 2776, 0, 940, 0, 286, 0, 0, 2012, 0, 3942, 0, 5362, 5404, 0)
    s92 = (214, 236, 0, 0, 286, 0, 830, 0, 0, 1098, 0, 0, 88, 594, 970, 0, 0, 1746, 664, 0, 0, 1388, 0, 470, 0, 286, 0, 0, 1006, 0, 3942, 0, 5362, 2702, 0)
    s93 = (396, 230, 0, 0, 572, 0, 468, 0, 0, 1098, 0, 0, 1670, 594, 1940, 0, 0, 1460, 2002, 0, 0, 1606, 0, 940, 0, 3924, 0, 0, 2012, 0, 2860, 0, 5362, 5404, 0)
    s94 = (214, 230, 152, 416, 518, 200, 830, 776, 400, 1098, 1120, 552, 1670, 594, 598, 48, 664, 1746, 2002, 1024, 1160, 1606, 1960, 3514, 720, 286, 1208, 2896, 4082, 2280, 3942, 1920, 5362, 1174, 2960)
    
    sq1 = (72, 106, 0, 0, 304, 0, 404, 0, 0, 494, 0, 0, 874, 362, 200, 0, 0, 964, 986, 0, 0, 698, 0, 1808, 0, 228, 0, 0, 1876, 0, 1952, 0, 2586, 392, 0)
    sq2 = (65, 192, 127, 276, 216, 204, 323, 310, 504, 20, 172, 408, 180, 494, 384, 401, 540, 2, 1068, 695, 1776, 948, 599, 408, 1126, 752, 1271, 1932, 960, 1656, 952, 3372, 1669, 1692, 1037)
    sq3 = (168, 134, 296, 320, 200, 408, 360, 552, 416, 378, 64, 392, 854, 30, 616, 992, 584, 920, 274, 1664, 2328, 1702, 3032, 1576, 480, 744, 1592, 2208, 3464, 2104, 344, 3712, 130, 1864, 4064)
    
    s151 = (37, 205, 43, 235, 265, 295, 61, 67, 355, 73, 79, 415, 445, 97, 505, 103, 535, 109, 565, 127, 655, 685, 139, 745, 151, 157, 163, 835, 865, 895, 181, 955, 193, 985, 199)
    s152 = (37, 205, 215, 47, 265, 59, 61, 335, 71, 73, 395, 83, 445, 97, 505, 515, 107, 109, 565, 635, 131, 685, 695, 745, 755, 157, 815, 167, 865, 179, 181, 191, 193, 985, 995)
    s131 = (37, 123, 129, 47, 159, 59, 61, 201, 71, 73, 237, 83, 267, 97, 303, 309, 107, 109, 339, 381, 131, 411, 417, 447, 453, 157, 489, 167, 519, 179, 181, 191, 193, 591, 597)
    s132 = (37, 41, 129, 141, 53, 177, 61, 201, 213, 73, 237, 249, 89, 97, 101, 309, 321, 109, 113, 381, 393, 137, 417, 149, 453, 157, 489, 501, 173, 537, 181, 573, 193, 197, 597)
    s133 = (111, 41, 129, 47, 159, 177, 183, 201, 71, 73, 79, 249, 89, 97, 303, 103, 321, 327, 113, 127, 393, 137, 417, 447, 151, 471, 489, 167, 519, 537, 543, 191, 193, 591, 199)
    spm1 = (36, 42, 42, 48, 54, 60, 60, 66, 72, 72, 78, 84, 90, 96, 102, 102, 108, 108, 114, 126, 132, 138, 138, 150, 150, 156, 162, 168, 174, 180, 180, 192, 192, 198, 198)
    spm2 = (36, 40, 44, 48, 52, 60, 60, 68, 72, 72, 80, 84, 88, 96, 100, 104, 108, 108, 112, 128, 132, 136, 140, 148, 152, 156, 164, 168, 172, 180, 180, 192, 192, 196, 200)
    if a0 == s1:
        for x in z2dict[key2]:
            x.oldlabel = "864.4.a.a*(0or1)"
    if a0 == s2:
        for x in z2dict[key2]:
            x.oldlabel = "128.4.a.a*(0or1)"
    if a0 == s3:
        for x in z2dict[key2]:
            x.oldlabel = "108.4.a.a*(0or1)"
    if a0 == s4:
        for x in z2dict[key2]:
            x.oldlabel = "32.4.a.a*(0or1)"
    if a0 == s5:
        for x in z2dict[key2]:
            x.oldlabel = "12.4.a.a*(1/2or1)"
    if a0 == s6:
        for x in z2dict[key2]:
            x.oldlabel = "6.4.a.a*(1/2or1)"
    if a0 == s7:
        for x in z2dict[key2]:
            x.oldlabel = "128.4.b.a*(3/4or1)"
    if a0 == s8:
        for x in z2dict[key2]:
            x.oldlabel = "96.4.a.b*(1/2or1)"
    if a0 == s91:
        for x in z2dict[key2]:
            x.oldlabel = "288.4.a.d"
    if a0 == s92:
        for x in z2dict[key2]:
            x.oldlabel = "288.4.a.d*(1/2or1)"
    if a0 == s93:
        for x in z2dict[key2]:
            x.oldlabel = "128.4.b.c"
    if a0 == s94:
        for x in z2dict[key2]:
            x.oldlabel = "32.4.a.b+?"
    if a0 == sq1:
        for x in z2dict[key2]:
            x.oldlabel = "?A"
    if a0 == sq2:
        for x in z2dict[key2]:
            x.oldlabel = "?B"
    if a0 == sq3:
        for x in z2dict[key2]:
            x.oldlabel = "?C"
            
    if a0 == s151:
        for x in z2dict[key2]:
            x.oldlabel = "p*(1or5)A"
    if a0 == s152:
        for x in z2dict[key2]:
            x.oldlabel = "p*(1or5)B"
    if a0 == s131:
        for x in z2dict[key2]:
            x.oldlabel = "p*(1or3)A"
    if a0 == s132:
        for x in z2dict[key2]:
            x.oldlabel = "p*(1or3)B"
    if a0 == s133:
        for x in z2dict[key2]:
            x.oldlabel = "p*(1or3)C"
    if a0 == spm1:
        for x in z2dict[key2]:
            x.oldlabel = "p+(-1or1)A"
    if a0 == spm2:
        for x in z2dict[key2]:
            x.oldlabel = "p+(-1or1)B"

labels = list(set(z2dict[key2][0].oldlabel for key2 in z2dict))
labels.sort(key=lambda x:(len(x), x))

'''
labeldict = dict()
for key in apdict:
    label = apdict[key][0].oldlabel
    if label in labeldict:
        labeldict[label].add(key)
    else:
        labeldict[label] = set([key])


for label in labeldict:
    if len(labeldict[label]) > 1:
        print()
        print(label, labeldict[label])
'''
        
import json

my_dict = dict()
for key2 in z2dict:
    newdict = dict()
    hd = z2dict[key2][0]
    newkey = str(key2)
    newdict["tdeg"] = hd.tdeg
    newdict["zdeg"] = hd.zdeg
    newdict["z5"] = [list(str(x) for x in hd.z5)]
    newdict["ap"] = hd.ap
    newdict["PFO"] = hd.PFOstr
    newdict["info"] = hd.info
    newdict["oldlabel"] = hd.oldlabel
    newdict["ind"] = hd.ind
    newdict["disc"] = hd.disc
    newdict["datum"] = [list(str(x) for x in h.tup) for h in z2dict[key2]]
    my_dict[newkey] = newdict

# 保存为 JSON 文件
with open("data2.json", "w", encoding="utf-8") as f:
    json.dump(my_dict, f, ensure_ascii=False, indent=4)

print("字典已保存为 data2.json")