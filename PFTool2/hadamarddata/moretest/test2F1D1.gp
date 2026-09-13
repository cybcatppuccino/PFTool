default(parisize,"1G")
ppw=2

\\ 已知数据
testlst = [[1/12, 5/12], [7/12,11/12], [1/8, 3/8], [5/8,7/8], [1/6, 1/3], [5/6,2/3], [1/4, 3/4], [1/6, 1/2],[5/6,1/2], [1/3, 2/3], [1/4, 1/2], [3/4,1/2], [1/3, 1/2], [2/3,1/2], [1/2, 1/2], [1/6, 5/6],[1/12,7/12],[5/12,11/12],[1/8,5/8],[3/8,7/8],[1/6,2/3],[5/6,1/3],[1/3,1/3],[1/4,1/4],[1/6,1/6],[2/3,2/3],[3/4,3/4],[5/6,5/6],[1/6,1/4],[1/6,3/4],[5/6,1/4],[5/6,3/4]];
powoneminusq = [-1,-(23/24),-(11/12),-(7/8),-(5/6),-(19/24),-(3/4),-(17/24),-(2/3),-(5/8),-(7/12),-(13/24),-(1/2),-(11/24),-(5/12),-(3/8),-(1/3),-(7/24),-(1/4),-(5/24),-(1/6),-(1/8),-(1/12),-(1/24),0,1/24,1/12,1/8,1/6,5/24,1/4,7/24,1/3,3/8,5/12,11/24,1/2,13/24,7/12,5/8,2/3,17/24,3/4,19/24,5/6,7/8,11/12,23/24,1];

cf33(g1, g2, primes) = {
    my(max_p = vecmax(primes));
    my(coeffs1 = Vec(g1 + O(q^(max_p+1))));
    my(coeffs2 = Vec(g2 + O(q^(max_p+1))));
    
    my(prefix_sum = 0);  \\ 当前的前缀和
my(toosmall=0);
    
    for(i = 1, #primes,
        my(p = primes[i]);
        
        \\ 累加从上一个位置到当前位置的系数乘积
        for(j = if(i==1, 1, primes[i-1]), p-1,
            prefix_sum += coeffs1[j] * coeffs2[j]
        );
        
        \\ 使用当前的前缀和进行检查
        my(a = prefix_sum);
        my(result = lift(a + O(p^ppw)));
        if(result > p^ppw/2, result -= p^ppw);
        
        if(abs(result)^2 >= 4*p^3,
            return(0)
        );
        \\if(abs(result)^2 >= 4*p^3,
        \\    toosmall=0
        \\);
    );
    return(1-toosmall);
};




\\ 主搜索循环 - 优化版
{
    my(totalTasks = 0, taskCount = 0);
    my(primes = vector(43, i, prime(i+3))); 

\\ 初始化存储空间
polys = vector(#powoneminusq, i, vector(#testlst, rs, 0));

\\ 预先生成所有的多项式
for(i = 1, #powoneminusq,
    my(k = powoneminusq[i]);
    for(rs = 1, #testlst,
        my(r = testlst[rs][1], s = testlst[rs][2]);
        polys[i][rs] = (1 - q^2 + O(q^201))^k * hypergeom([r, s], [1], q + O(q^201));
    )
);


    taskCount = 0;
    K = 0;

for(i = 1, #powoneminusq,
    my(k1 = powoneminusq[i]);
    
    for(j = 1, #powoneminusq,
        my(k2 = powoneminusq[j]);

        for(rs1 = 1, #testlst,
            my(g1 = polys[i][rs1]);  \\ 直接取出来
            
            my(rs_start = 1);  \\ 对称去重
            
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


