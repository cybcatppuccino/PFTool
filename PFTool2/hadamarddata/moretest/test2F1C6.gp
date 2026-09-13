default(parisize,"1G")

\\ 已知数据
testlst = [[1/2,1/2],[1/5,2/5],[1/5,3/5],[1/5,4/5],[2/5,3/5],[2/5,4/5],[3/5,4/5],[1/10,3/10],[1/10,7/10],[1/10,9/10],[3/10,7/10],[3/10,9/10],[7/10,9/10],[1/4,1/4],[1/4,3/4],[3/4,3/4]];
powoneminusq = [-1,-(19/20),-(9/10),-(17/20),-(4/5),-(3/4),-(7/10),-(13/20),-(3/5),-(11/20),-(1/2),-(9/20),-(2/5),-(7/20),-(3/10),-(1/4),-(1/5),-(3/20),-(1/10),-(1/20),0,1/20,1/10,3/20,1/5,1/4,3/10,7/20,2/5,9/20,1/2,11/20,3/5,13/20,7/10,3/4,4/5,17/20,9/10,19/20,1];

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
        my(result = lift(a + O(p^2)));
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
    K = 130000;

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


