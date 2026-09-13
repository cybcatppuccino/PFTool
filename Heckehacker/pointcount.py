pr = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, \
73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, \
151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]

import numpy as np
from numba import njit

@njit
def fast_power(base, exp, mod):
    """
    快速幂算法：计算 (base^exp) % mod
    """
    result = 1
    base = base % mod
    while exp > 0:
        if exp % 2 == 1:
            result = (result * base) % mod
        exp = exp >> 1
        base = (base * base) % mod
    return result

@njit
def is_quadratic_residue(a, p):
    """
    判断a是否为模p的二次剩余
    使用欧拉准则：a是二次剩余当且仅当 a^((p-1)/2) ≡ 1 (mod p)
    """
    if a % p == 0:
        return True  # 0是二次剩余
    legendre_symbol = fast_power(a, (p - 1) // 2, p)
    return legendre_symbol == 1

@njit
def count_points_curve(c, p):
    """
    计算椭圆曲线 y^2 = 4x^3 - cx - c 在模p下的点数
    
    参数:
    c: 曲线参数
    p: 素数模数
    
    返回:
    点数（包括无穷远点）
    """
    # 初始化计数器，包括无穷远点
    count = 1
    
    # 遍历所有可能的x值
    for x in range(p):
        # 计算右边：4x^3 - cx - c
        x_squared = (x * x) % p
        x_cubed = (x_squared * x) % p
        right_side = (4 * x_cubed - c * x - c) % p
        
        # 判断right_side是否为二次剩余
        if is_quadratic_residue(right_side, p):
            if right_side == 0:
                # y^2 = 0，只有一个解 y = 0
                count += 1
            else:
                # y^2 = right_side，有两个解
                count += 2
    
    return count

@njit
def mod_inverse(a, p):
    """
    计算a模p的逆元，使用费马小定理：a^(-1) ≡ a^(p-2) (mod p)
    """
    return fast_power(a, p - 2, p)


@njit
def compute_sum_product(p):
    """
    计算 sum_{c≠0,1} count_points_curve(27*c/(c-1),p) * count_points_curve(27/(1-c),p)
    
    参数:
    p: 奇素数，p > 3
    
    返回:
    求和结果
    """
    total_sum = 0
    
    # 遍历所有c ≠ 0, 1 (mod p)
    for c in range(2, p):  # c = 2, 3, ..., p-1
        # 计算 27*c/(c-1) mod p
        numerator1 = (27 * c) % p
        denominator1 = (c - 1) % p
        param1 = (numerator1 * mod_inverse(denominator1, p)) % p
        
        # 计算 27/(1-c) mod p
        numerator2 = 27 % p
        denominator2 = (1 - c) % p
        param2 = (numerator2 * mod_inverse(denominator2, p)) % p
        
        # 计算两个曲线的点数乘积
        count1 = count_points_curve(param1, p)
        count2 = count_points_curve(param2, p)
        product = count1 * count2
        
        total_sum += product
    
    return total_sum

if __name__ == "__main__":
    outlst = []
    for p in pr:
        a = compute_sum_product(p)
        print(p, a)
        outlst.append((p, a))
    print(outlst)

