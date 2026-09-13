\\ 已知数据
testlst = [[-1/4, 3/4, 3/4,1/20, 7/10, 9/10]];

\\ 新版主搜索循环 - 利用前缀和优化
{
    my(primes = vector(44, i, prime(i+2)));  
    my(max_p = vecmax(primes));              \\ 最大素数决定展开阶数

    for(i = 1, #testlst,
        my(k1 = testlst[i][1]);
        my(r1 = testlst[i][2]);
        my(s1 = testlst[i][3]);
        my(k2 = testlst[i][4]);
        my(r2 = testlst[i][5]);
        my(s2 = testlst[i][6]);

        \\ 预先计算 g1 和 g2 到最大素数位
        my(g1 = (1 - q + O(q^(max_p + 1)))^k1 * hypergeom([r1, s1], [1], q + O(q^(max_p + 1))));
        my(g2 = (1 - q + O(q^(max_p + 1)))^k2 * hypergeom([r2, s2], [1], q + O(q^(max_p + 1))));

        \\ 提取系数数组（注意 Vec 是从 q^1 开始）
        my(coeffs1 = Vec(g1));
        my(coeffs2 = Vec(g2));

        \\ 计算所有素数对应的结果值并判断是否全部小于阈值
        my(results = vector(#primes));
        my(all_good = 1);  \\ 标志变量：是否所有都满足条件

        my(prefix_sum = 0);
        for(j = 1, #primes,
            my(p = primes[j]);

            \\ 累加从上一个位置到当前位置的乘积项
            for(n = if(j == 1, 1, primes[j-1] + 1), p,
                prefix_sum += coeffs1[n] * coeffs2[n];
            );

            \\ 取模处理得到最终 result
            my(a = prefix_sum);
            my(result = lift(a + O(p^2)));
            if(result > p^2/2, result -= p^2);
            if(result <= -p^2/2, result += p^2);

            results[j] = result;

            \\ 检查是否超出范围
            if(abs(result) >= 2*p^(3/2),
                all_good = 1;
            )
        );

        \\ 如果全部符合条件，则打印输出
        if(all_good,
            print("['", polcoeff(g1, 2) * polcoeff(g2, 2), ", ", polcoeff(g1, 3) * polcoeff(g2, 3), "',");
            print(results, "],");
        )
    )
}



