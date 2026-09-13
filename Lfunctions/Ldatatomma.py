from LfunctionsL2L4get import L2 as L2
from LfunctionsL2L4get import L4 as L4

# 创建或打开data.txt文件
with open('data.txt', 'w', encoding='utf-8') as file:    
    # 定义函数f(x)，这里用示例函数
    def f(x):
        return '{"' + str(x[0]) + '/' + str(x[1]) + '", ' + str(x[2]).replace('[','{').replace(']','}') + ',' + str(x[3]) + ',' + str(0 if abs(x[4])<1e-10 else x[4]) + '}'
    
    # 对每个x in L4，写入f(x)到文件中
    file.write('L4 = {')
    for x in range(len(L4)):
        file.write(f(L4[x]) + ('' if x == len(L4)-1 else ',') + '\n')
    file.write('};')    

print("数据已写入data.txt文件")
