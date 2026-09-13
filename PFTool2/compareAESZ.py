from readforms import formlst, formdct
import pickle
import os
from LLL import reduction as red
import math
from fractions import Fraction as fr
import AESZ
from sympy import factorint
import numpy as np
from numba import njit

def fact(x):
    if type(x) == type(1):
        return factorint(x)
    else:
        dic = factorint(x.numerator)
        dic2 = factorint(x.denominator)
        for key in dic2:
            dic[key] = -dic2[key]
        return dic

@njit
def absmod(a, p):
    res = a % p
    if 2*res > p:
        return res - p
    else:
        return res

@njit
def inv(a, p):
    # 处理负数情况
    a = a % p
    if a == 0:
        return 0  # 0 的逆元不存在
    
    # 扩展欧几里得算法
    old_r, r = a, p
    old_s, s = 1, 0
    
    while r != 0:
        quotient = old_r // r
        old_r, r = r, old_r - quotient * r
        old_s, s = s, old_s - quotient * s
    
    # 如果 gcd(a, p) != 1，则逆元不存在
    if old_r != 1:
        return 0
    
    # 确保结果为正
    return old_s % p

@njit
def gcd(a, b):
    # 处理负数
    a = abs(a)
    b = abs(b)
    
    # 欧几里得算法
    while b != 0:
        a, b = b, a % b
    
    return a

@njit
def powmod(base, exponent, modulus):
    if modulus == 1:
        return 0
    
    # 处理负指数的情况
    if exponent < 0:
        # 计算模逆元
        base_inv = inv(base, modulus)
        if base_inv == 0:  # 逆元不存在
            return 0
        return powmod(base_inv, -exponent, modulus)
    
    # 处理指数为0的情况
    if exponent == 0:
        return 1
    
    # 快速幂算法
    result = 1
    base = base % modulus
    
    while exponent > 0:
        # 如果当前位是1，乘以对应的幂
        if exponent % 2 == 1:
            result = (result * base) % modulus
        
        # 平方底数
        base = (base * base) % modulus
        # 右移指数（相当于除以2）
        exponent = exponent // 2
    
    return result

def read_and_process_polynomials(innum):
    try:
        # 构建完整的文件路径
        full_path = "ap/" + str(innum) + '.txt'
        with open(full_path, 'r', encoding='utf-8') as file:
            line = file.readline().strip()  # 读取第一行并去除首尾空白
            return eval(line)
    except FileNotFoundError:
        return []
    except Exception:
        return []

def check(innum, bnd=15, prnt=False, is_mod_p2=False):
    outlst = []
    lst = read_and_process_polynomials(innum)
    if lst == []:
        return outlst
    lst2 = [[] for _ in range(3)]
    pr = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    for i in range(3, 25):
        lst2.append(lst[i-3][1])
    for name in formdct:
        form = formdct[name][0]
        checklst = []
        checkprm = 0
        for i in range(3, 25):
            p2 = pr[i] ** 2
            prm = False
            for j in lst2[i]:
                if form[i] != None and j[1] != None:
                    if is_mod_p2:
                        if abs(absmod(j[1],p2)) == abs(absmod(form[i],p2)):
                            prm = True
                            checklst.append([pr[i], j[0], j[1]])
                    else:
                        if abs(j[1]) == abs(form[i]):
                            prm = True
                            checklst.append([pr[i], j[0], j[1]])
            if prm:
                checkprm += 1
        if checkprm >= bnd:
            outlst.append((name, checkprm, checklst))
            if prnt:
                print(name, checkprm)
                print('data = ', str(checklst).replace('[','{').replace(']','}'))
                print('form = ', formdct[name])
                print()
    return outlst

def CRT(data):
    # 统计每个素数出现的次数
    prime_counts = {}
    for pair in data:
        prime = pair[0]
        prime_counts[prime] = prime_counts.get(prime, 0) + 1

    # 找出只出现一次的素数
    unique_primes = {prime for prime, count in prime_counts.items() if count == 1}
    double_primes = {prime for prime, count in prime_counts.items() if count == 2}
    if len(unique_primes) >= len(double_primes):
        k = 1
    else:
        k = 2
    
    if k == 1:
        moduli = list(unique_primes)
    else:
        moduli = list(double_primes)
    remainders = [sum(pair[1] for pair in data if pair[0] == prime) for prime in moduli]

    # 实现中国剩余定理
    def extended_gcd(a, b):
        if a == 0:
            return b, 0, 1
        gcd, x1, y1 = extended_gcd(b % a, a)
        x = y1 - (b // a) * x1
        y = x1
        return gcd, x, y

    def chinese_remainder_theorem(remainders, moduli):
        # 计算所有模数的乘积
        total_modulus = 1
        for prime in moduli:
            total_modulus *= prime
        
        result = 0
        for r, m in zip(remainders, moduli):
            # 计算 M_i = M/m_i
            Mi = total_modulus // m
            # 计算 M_i 的模逆
            gcd, inv, _ = extended_gcd(Mi, m)
            if gcd != 1:
                raise ValueError("模数不互质")
            # 确保逆元为正数
            inv = inv % m
            # 累加到结果中
            result += r * Mi * inv
        
        return result % total_modulus, total_modulus

    # 使用中国剩余定理求解
    try:
        Cres = chinese_remainder_theorem(remainders, moduli)
        return Cres[0], Cres[1], k
    except ValueError as e:
        print(f"错误: {e}")
        return 0, 0, 0

def findr(data, LLLbnd=10000):
    bb, NN, kk = CRT(data)
    res = red([[1,0,bb],[0,1,NN]])
    if (abs(res[0][0]) + abs(res[0][1]) + abs(res[0][2]))*LLLbnd >= (abs(res[1][0]) + abs(res[1][1]) + abs(res[1][2])):
        return None, 0
    else:
        return fr(res[0][2],res[0][0]), kk

def check1a(n, checkbnd=15, LLLbnd=10000, is_mod_p2=False):
    outlst = []
    data = check(n, bnd=checkbnd, prnt=False, is_mod_p2=is_mod_p2)
    for item in data:
        fnd = findr(item[2], LLLbnd)
        if fnd[0] != None:
            twprimes = []
            for n in range(25):
                p = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97][n]
                a = fnd[0].numerator
                b = fnd[0].denominator
                if b % p != 0:
                    res = (pow(b, -1, p) * a) % p
                    for da in item[2]:
                        if da[0] == p and da[1] == res and da[2] == formdct[item[0]][0][n]:
                            twprimes.append(p)
            outlst.append((item[0], fnd[0], fact(fnd[0]), fnd[1], len(twprimes) > 5))
    return outlst


# 导出字典为pickle文件
def export_to_pickle(data, file_name):
    try:
        # 确保文件名以.pkl结尾
        if not file_name.endswith('.pkl'):
            file_name += '.pkl'
        
        # 写入pickle文件
        with open(file_name, 'wb') as f:
            pickle.dump(data, f)
        print(f"数据已成功保存到 {os.path.abspath(file_name)}")
    except Exception as e:
        print(f"保存失败: {e}")


# 从pickle文件读取数据
def load_from_pickle(file_name):
    try:
        # 确保文件名以.pkl结尾
        if not file_name.endswith('.pkl'):
            file_name += '.pkl'
        
        # 检查文件是否存在
        if not os.path.exists(file_name):
            return None
        
        # 读取pickle文件
        with open(file_name, 'rb') as f:
            data = pickle.load(f)
        print(f"数据已成功从 {os.path.abspath(file_name)} 加载")
        return data
    except Exception as e:
        print(f"加载失败: {e}")
        return None

def findform(lst):
    for n in lst:
        findformdct = load_from_pickle("findformdata")
        print(n)
        res = check1a(n)
        for item in res:
            if item[0] in findformdct:
                new = (n,) + item[1:]
                if new not in findformdct[item[0]]:
                    findformdct[item[0]].append(new)
            else:
                findformdct[item[0]]=[(n, AESZ.AESZinfolist[n][2]) + item[1:]]
        export_to_pickle(findformdct, "findformdata")
    return findformdct

findformdct = load_from_pickle("findformdata")
NONENUM = 99999999

def generatecheck2lst(innum1, innum2, is_mod_p2=False):
    pr = np.array([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97], dtype=np.int64)
    lst = read_and_process_polynomials(innum1)
    if lst == []:
        return None
    lst2 = np.full((25, 97), NONENUM, dtype=np.int64)
    lst3 = np.full((25, 97), NONENUM, dtype=np.int64)
    for i in range(3, 25):
        p2 = pr[i] ** 2
        lst2[i][0] = 0
        for j in lst[i-3][1]:
            if j[1] != None:
                lst2[i][0] += 1
                lst2[i][lst2[i][0]] = j[0]
                lst3[i][lst2[i][0]] = j[1] if not is_mod_p2 else absmod(j[1], p2)

    lss = read_and_process_polynomials(innum2)
    if lss == []:
        return None
    lss2 = np.full((25, 97), NONENUM, dtype=np.int64)
    for i in range(3, 25):
        for j in lss[i-3][1]:
            if j[1] != None:
                lss2[i][j[0]] = j[1]
    return lst2, lst3, lss2

@njit
def check2p(lst2, lst3, lss2, bnd=15, searchbnd=20):
    NONENUM = 99999999
    outlst = np.full((searchbnd+1, 5, 200), 0, dtype=np.int64)
    pr = np.array([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97], dtype=np.int64)
    nlst = np.array([1, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 25, 125, 625, 3125, 49, 343, 2401, 35, 175, 245, 1225, 121, 55, 77, 385, 169, 65, 91, 143, 289, 85, 119, 187, 221, 361, 95, 133, 209, 247, 323, 115, 161, 145, 203, 155, 185], dtype=np.int64)
    p2L, p2U, p3L, p3U, p5L, p5U, p7L, p7U = -8, 4, -3, 2, 0, 1, 0, 0
    for pm in range(2):
        for p2 in range(p2L, p2U+1):
            for p3 in range(p3L, p3U+1):
                for p5 in range(p5L, p5U+1):
                    for p7 in range(p7L, p7U+1):
                        for n1 in nlst:
                            if (p5 > 0 and n1 % 5 == 0) or (p7 > 0 and n1 % 7 == 0):
                                continue
                            form = np.full(25, NONENUM, dtype=np.int64)
                            for i in range(4, 25):
                                p = pr[i]
                                if gcd(n1, p) == 1:
                                    form[i] = lss2[i][(powmod(-1, pm, p) * powmod(2, p2, p) * powmod(3, p3, p) * powmod(5, p5, p) * powmod(7, p7, p) * powmod(n1, -1, p)) % p]
                            checklst = np.full((200, 3), NONENUM, dtype=np.int64)
                            checklst[0][0] = 0
                            checkprm = 0
                            for i in range(5, 25):
                                prm = False
                                for j in range(lst2[i][0]):
                                    fres = lst2[i][j]
                                    fterm = lst3[i][j]
                                    if fterm != NONENUM and form[i] != NONENUM and abs(fterm) == abs(form[i]):
                                        prm = True
                                        checklst[0][0] += 1
                                        checklst[checklst[0][0]][0] = pr[i]
                                        checklst[checklst[0][0]][1] = fres
                                        checklst[checklst[0][0]][2] = fterm                                        
                                if prm:
                                    checkprm += 1
                            if checkprm >= bnd:
                                outlst[0][0][0] += 1
                                outlst[outlst[0][0][0]][0][0] = pm
                                outlst[outlst[0][0][0]][0][1] = p2
                                outlst[outlst[0][0][0]][0][2] = p3
                                outlst[outlst[0][0][0]][0][3] = p5
                                outlst[outlst[0][0][0]][0][4] = p7
                                outlst[outlst[0][0][0]][0][5] = n1
                                outlst[outlst[0][0][0]][0][6] = checkprm
                                outlst[outlst[0][0][0]][1][0] = checklst[0][0]
                                for j in range(1, checklst[0][0]+1):
                                    outlst[outlst[0][0][0]][1][j] = checklst[j][0]
                                    outlst[outlst[0][0][0]][2][j] = checklst[j][1]
                                    outlst[outlst[0][0][0]][3][j] = checklst[j][2]
                                for j in range(25):
                                    outlst[outlst[0][0][0]][4][j] = form[j]
                                if outlst[0][0][0] >= searchbnd:
                                    return outlst
    return outlst

def check2q(n1, n2, bnd=15, searchbnd=20, is_mod_p2=False):
    out0 = generatecheck2lst(n1, n2, is_mod_p2=is_mod_p2)
    if out0 == None:
        return []
    NONENUM = 99999999
    int2 = lambda x: int(x) if x != NONENUM else None
    lst2, lst3, lss2 = out0
    outlst0 = check2p(lst2, lst3, lss2, bnd=bnd, searchbnd=searchbnd)
    outlst = []
    for i in range(1, outlst0[0][0][0]+1):
        pm = outlst0[i][0][0]
        p2 = outlst0[i][0][1]
        p3 = outlst0[i][0][2]
        p5 = outlst0[i][0][3]
        p7 = outlst0[i][0][4]
        n1 = outlst0[i][0][5]
        checknum = int(outlst0[i][0][6])
        checklst = list((int(outlst0[i][1][j]), int(outlst0[i][2][j]), int(outlst0[i][3][j])) for j in range(1, 1+outlst0[i][1][0]))
        form = list(int2(outlst0[i][4][j]) for j in range(25))
        new = (fr(-1, 1)**pm * fr(2, 1)**p2 * fr(3, 1)**p3 * fr(5, 1)**p5 * fr(7, 1)**p7 / fr(n1, 1), checknum, checklst, form)
        outlst.append(new)
    return outlst

def check2a(n1, n2, checkbnd=15, searchbnd=20, LLLbnd=10000, is_mod_p2=False):
    outlst = []
    data = check2q(n1, n2, bnd=checkbnd, searchbnd=searchbnd, is_mod_p2=is_mod_p2)
    if data == []:
        return []
    for item in data:
        num2 = item[0]
        form = item[3]
        fnd = findr(item[2], LLLbnd)
        if fnd[0] != None:
            num1 = fnd[0]
            twprimes = []
            for n in range(25):
                p = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97][n]
                a = fnd[0].numerator
                b = fnd[0].denominator
                if b % p != 0:
                    res = (pow(b, -1, p) * a) % p
                    for da in item[2]:
                        if da[0] == p and da[1] == res and da[2] == -form[n]:
                            twprimes.append(p)
            outlst.append((num1, num2, fnd[1], len(twprimes) > 5))
    return outlst

def findform2(m, lst=range(1, 552), is_mod_p2=False):
    for n in lst:
        if n % 30 == 0:
            print(n)
        res = check2a(m, n, is_mod_p2=is_mod_p2)
        if res != []:
            print(m, n, res)
        res2 = check2a(n, m, is_mod_p2=is_mod_p2)
        if res2 != []:
            print(n, m, res2)

# print(check2a(AESZ.se('17'), 1165))
# print(check1a(AESZ.se('5')))
# findform2(AESZ.se('4'))
'''
for n1 in (-45,-46,-184,-410):
    findform2(n1, is_mod_p2=True)
'''
'''
for n1 in range(151, 181):
    findform2(AESZ.se(str(n1)))
'''

#print(check1a(AESZ.se('3'), is_mod_p2=True))
#print(check1a(9947, is_mod_p2=True))


for nn in range(9901, 9948):
    print(nn, check1a(nn, is_mod_p2=True))
