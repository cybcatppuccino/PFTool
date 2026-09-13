import numpy as np
from numba import njit

a54d=[0, 1, 2, 0, 4, 12, 0, -7, 8, 0, 24, 60, 0, -79, -14, 0, 16, -108, 0, \
11, 48, 0, 120, -132, 0, 19, -158, 0, -28, 96, 0, 20, 32, 0, -216, \
-84, 0, -169, 22, 0, 96, 192, 0, 488, 240, 0, -264, 204, 0, -294, 38, \
0, -316, 360, 0, 720, -56, 0, 192, 156, 0, 83, 40, 0, 64, -948, 0, \
47, -432, 0, -168, 216, 0, -511, -338, 0, 44, -420, 0, -529, 192, 0, \
384, -1128, 0, -1296, 976, 0, 480, 36, 0, 553, -528, 0, 408, 132, 0, \
605, -588]
a54c=[0, 1, 2, 0, 4, 3, 0, 29, 8, 0, 6, -57, 0, 20, 58, 0, 16, -72, 0, \
-106, 12, 0, -114, 174, 0, -116, 40, 0, 116, -210, 0, 47, 32, 0, \
-144, 87, 0, 2, -212, 0, 24, -6, 0, 218, -228, 0, 348, 474, 0, 498, \
-232, 0, 80, 81, 0, -171, 232, 0, -420, 84, 0, 56, 94, 0, 64, 60, 0, \
-142, -288, 0, 174, 360, 0, -1159, 4, 0, -424, -1653, 0, -160, 48, 0, \
-12, 735, 0, -216, 436, 0, -456, -954, 0, 580, 696, 0, 948, -318, 0, \
191, 996]
a27=[0, 1, -3, 0, 1, -15, 0, -25, 21, 0, 45, 15, 0, 20, 75, 0, -71, -72, \
0, 2, -15, 0, -45, -114, 0, 100, -60, 0, -25, -30, 0, 101, 45, 0, \
216, 375, 0, -430, -6, 0, -315, 30, 0, 110, 15, 0, 342, 330, 0, 282, \
-300, 0, 20, -621, 0, -225, -525, 0, 90, 660, 0, -376, -303, 0, 433, \
-300, 0, -250, -72, 0, -1125, 360, 0, 785, 1290, 0, 2, -375, 0, 488, \
1065, 0, -90, -489, 0, 1080, -330, 0, 315, 450, 0, -500, -114, 0, \
-990, -30, 0, -1105, -846]

def plist(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            for j in range(i*i, n + 1, i):
                sieve[j] = False
    primes = []
    for i in range(2, n + 1):
        if sieve[i]:
            primes.append(i)
    
    return primes

@njit
def countE(p, s, t):
    """
    s(x^3 + y^3 + z^3) = 3t*xyz
    """
    cubes = np.empty(p, dtype=np.int64)
    for i in range(p):
        cubes[i] = (i * i * i) % p
    
    s_mod = s % p
    three_t = (3 * t) % p
    
    count1 = 0
    if s_mod == 0:
        count1 = 2 * p - 1
    else:
        for y in range(p):
            y_cube = cubes[y]
            for z in range(y, p):
                z_cube = cubes[z]
                left_side = (s_mod * (1 + y_cube + z_cube)) % p
                right_side = (three_t * y * z) % p
                
                if left_side == right_side:
                    if y == z:
                        count1 += 1
                    else:
                        count1 += 2
    
    count2 = 0
    if s_mod == 0:
        count2 = p
    else:
        if (p-1) % 3 == 0:
            count2 = 3
        else:
            count2 = 1
    
    count3 = 0
    if s_mod == 0:
        count3 = 1
    else:
        count3 = 0
    
    return count1 + count2 + count3

def countCY(p, a, b, c, d):
    """
    s(x^3+y^3+z^3)=3txyz
    (ct+ds)(x^3+y^3+z^3)=3(at+bs)xyz
    """
    fibs = np.empty(p+1, dtype=np.int64)
    for i in range(p):
        fibs[i] = countE(p, 1, i)
    fibs[p] = countE(p, 0, 1)
    count = 0
    if c%p == 0:
        count = fibs[p]*fibs[p]
    else:
        count = fibs[p]*fibs[(a*pow(c,-1,p))%p]
    for t in range(p):
        if (c*t+d) % p == 0:
            count += fibs[t] * fibs[p]
        else:
            count += fibs[t] * fibs[((a*t+b)*pow(c*t+d,-1,p))%p]
    return count

@njit
def amod(a, p):
    am = a % p
    return p-am if am > p//2 else am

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

'''
for p in plist(100)[2:]:
    themod = countCY(p, 0,1,1,0)%p
    a54dmod = a54d[p] % p
    a54cmod = a54c[p] % p
    a27mod = a27[p] % p
    print(p, themod-p if themod > p//2 else themod,
          a54dmod-p if a54dmod > p//2 else a54dmod,
          a54cmod-p if a54cmod > p//2 else a54cmod,
          a27mod-p if a27mod > p//2 else a27mod)

l = []
for p in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]:
    l.append(amod(a27[p], p))
print(l)
'''

'''
[2, 1, 2, 6, 4, 8, 10, 7, 15, 2, 6, 3, 4, 25, 25, 5, 8, 5, 9, 2, 12, 25, 3]
[2, 0, 5, 1, 6, 8, 6, 9, 11, 16, 13, 15, 16, 11, 21, 22, 20, 3, 0, 24, 34, 36, 23]
[0, 3, 4, 6, 4, 2, 1, 1, 8, 14, 11, 19, 1, 15, 11, 10, 18, 5, 18, 14, 9, 5, 38]
'''

@njit
def find(k, delta, bound):
    parr = np.array([5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97], dtype=np.int64)
    ac = np.array([2, 1, 2, 6, 4, 8, 10, 7, 15, 2, 6, 3, 4, 25, 25, 5, 8, 5, 9, 2, 12, 25, 3], dtype=np.int64)
    ad = np.array([2, 0, 5, 1, 6, 8, 6, 9, 11, 16, 13, 15, 16, 11, 21, 22, 20, 3, 0, 24, 34, 36, 23], dtype=np.int64)
    a2 = np.array([0, 3, 4, 6, 4, 2, 1, 1, 8, 14, 11, 19, 1, 15, 11, 10, 18, 5, 18, 14, 9, 5, 38], dtype=np.int64)
    fibs = np.empty((99, 99), dtype=np.int64)
    for p in parr:
        for i in range(p):
            fibs[p,i] = countE(p, 1, i)
        fibs[p,p] = countE(p, 0, 1)
    for a in range(k+1):
        for b in range(0 if a == 0 else -k, k+1):
            for c in range(-k, k+1):
                for d in range(-k, k+1):
                    if a * d == b * c or gcd(a,gcd(b,gcd(c,d))) != 1:
                        continue
                    countdelta_c = 0
                    countdelta_d = 0
                    countdelta_2 = 0
                    for n in range(len(parr)):
                        p = parr[n]
                        acp = ac[n]
                        adp = ad[n]
                        a2p = a2[n]
                        count = 0
                        if c%p == 0:
                            count = fibs[p,p]*fibs[p,p]
                        else:
                            count = fibs[p,p]*fibs[p,(a*inv(c,p))%p]
                        for t in range(p):
                            if (c*t+d) % p == 0:
                                count += fibs[p,t] * fibs[p,p]
                            else:
                                count += fibs[p,t] * fibs[p,((a*t+b)*inv(c*t+d,p))%p]
                        count = amod(count, p)
                        if abs(count-acp) <= delta:
                            countdelta_c += 1
                        if abs(count-adp) <= delta:
                            countdelta_d += 1
                        if abs(count-a2p) <= delta:
                            countdelta_2 += 1
                    if countdelta_c >= bound:
                        print(a,b,c,d, "#"+str(countdelta_c), "(54c)")
                    if countdelta_d >= bound:
                        print(a,b,c,d, "#"+str(countdelta_d), "(54d)")
                    if countdelta_2 >= bound:
                        print(a,b,c,d, "#"+str(countdelta_2), "(27)")
                        
