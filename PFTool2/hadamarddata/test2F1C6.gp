default(parisize,"1G")

\\ 已知数据
testlst = [[1/12, 5/12], [7/12,11/12], [1/8, 3/8], [5/8,7/8], [1/6, 1/3], [5/6,2/3], [1/4, 3/4], [1/6, 1/2],[5/6,1/2], [1/3, 2/3], [1/4, 1/2], [3/4,1/2], [1/3, 1/2], [2/3,1/2], [1/2, 1/2], [1/6, 5/6],[1/12,7/12],[5/12,11/12],[1/8,5/8],[3/8,7/8],[1/6,2/3],[5/6,1/3],[1/3,1/3],[1/4,1/4],[1/6,1/6],[2/3,2/3],[3/4,3/4],[5/6,5/6],[1/6,1/4],[1/6,3/4],[5/6,1/4],[5/6,3/4]];
powoneminusq = [-2,-(47/24),-(23/12),-(15/8),-(11/6),-(43/24),-(7/4),-(41/24),-(5/3),-(13/8),-(19/12),-(37/24),-(3/2),-(35/24),-(17/12),-(11/8),-(4/3),-(31/24),-(5/4),-(29/24),-(7/6),-(9/8),-(13/12),-(25/24),-1,-(23/24),-(11/12),-(7/8),-(5/6),-(19/24),-(3/4),-(17/24),-(2/3),-(5/8),-(7/12),-(13/24),-(1/2),-(11/24),-(5/12),-(3/8),-(1/3),-(7/24),-(1/4),-(5/24),-(1/6),-(1/8),-(1/12),-(1/24),0,1/24,1/12,1/8,1/6,5/24,1/4,7/24,1/3,3/8,5/12,11/24,1/2,13/24,7/12,5/8,2/3,17/24,3/4,19/24,5/6,7/8,11/12,23/24,1,25/24,13/12,9/8,7/6,29/24,5/4,31/24,4/3,11/8,17/12,35/24,3/2,37/24,19/12,13/8,5/3,41/24,7/4,43/24,11/6,15/8,23/12,47/24,2];

cf33(g1, g2, primes) = {
    my(max_p = vecmax(primes));
    my(coeffs1 = Vec(g1 + O(q^max_p)));
    my(coeffs2 = Vec(g2 + O(q^max_p)));
    
    my(prefix_sum = 0);  \\ 当前的前缀和
    
    for(i = 1, #primes,
        my(p = primes[i]);
        
        \\ 累加从上一个位置到当前位置的系数乘积
        for(j = if(i==1, 1, primes[i-1] + 1), p,
            prefix_sum += coeffs1[j] * coeffs2[j]
        );
        
        \\ 使用当前的前缀和进行检查
        my(a = prefix_sum);
        my(result = lift(2*a + O(p^2)));
        if(result > p^2/2, result -= p^2);
        if(result <= -p^2/2, result += p^2);
        
        if(abs(result)^2 >= 4*p^3,
            return(0)
        )
    );
    return(1)
};




\\ 主搜索循环 - 优化版
{
    my(totalTasks = 4820000, taskCount = 0);
    my(primes = vector(22, i, prime(i+3))); 

\\ 初始化存储空间
polys = vector(#powoneminusq, i, vector(#testlst, rs, 0));

\\ 预先生成所有的多项式
for(i = 1, #powoneminusq,
    my(k = powoneminusq[i]);
    for(rs = 1, #testlst,
        my(r = testlst[rs][1], s = testlst[rs][2]);
        polys[i][rs] = (1 - q + O(q^98))^k * hypergeom([r, s], [1], q + O(q^98));
    )
);


    taskCount = 0;
    K = 0;

for(i = 1, #powoneminusq,
    my(k1 = powoneminusq[i]);
    
    for(j = i, #powoneminusq,
        my(k2 = powoneminusq[j]);

        for(rs1 = 1, #testlst,
            my(g1 = polys[i][rs1]);  \\ 直接取出来
            
            my(rs_start = if(i == j, rs1, 1));  \\ 对称去重
            
            for(rs2 = rs_start, #testlst,
                my(g2 = polys[j][rs2]);  \\ 直接取出来
                
                taskCount++;
                
                \\ 断点续行：只执行taskCount >= K的任务
                if(taskCount >= K,
                    my(pass = cf33(g1, g2, primes));
                    
                    if(pass,
                        print([k1, testlst[rs1][1], testlst[rs1][2], k2, testlst[rs2][1], testlst[rs2][2]], ",");
                    );
                );
                
                if(taskCount % 10000 == 0,
                    print("Progress: ", taskCount, "/", totalTasks)
                )
            )
        )
    )
)


}


