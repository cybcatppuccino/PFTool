import os
from AESZ import tf
from AESZ import AESZinfolist as info
from runpari import run

def get(n, is_mod_p2=False):
    """
    计算 tf(n) 并将结果保存到子文件夹中
    
    Args:
        n: 正整数
    """
    # 计算输出
    if is_mod_p2:
        output = eval(run(tf(n), filename='DeformationMethodAESZmodp2.gp'))
    else:
        output = eval(run(tf(n), filename='DeformationMethodAESZ.gp'))
    if output == []:
        print("计算报错")
        return 0
    for sl in output:
        for ssl in sl[1]:
            if type(ssl[1]) != type(1):
                ssl[1] = None
            else:
                if abs(ssl[1]) > 4 * sl[0] ** 1.5:
                    print("计算失败")
                    return 0
    
    
    # 创建子文件夹（如果不存在）
    subfolder = "ap"  # 您可以根据需要修改文件夹名
    if not os.path.exists(subfolder):
        os.makedirs(subfolder)
    
    # 构造文件路径
    if is_mod_p2:
        filename = os.path.join(subfolder, f"-{n}.txt")
    else:
        filename = os.path.join(subfolder, f"{n}.txt")
    
    # 写入文件
    try:
        with open(filename, 'w', encoding='utf-8') as f:
            f.write(str(output))
        print(f"结果已保存到: {filename}")
    except Exception as e:
        print(f"保存文件时出错: {e}")

# 批量处理多个 n 值的函数
def get2(numbers, is_mod_p2=False):
    subfolder = "ap"
    
    # 确保子文件夹存在
    if not os.path.exists(subfolder):
        os.makedirs(subfolder)
    
    for n in numbers:
        if isinstance(n, int) and n > 0:
            # 检查文件是否已存在
            if is_mod_p2:
                filenameminus = os.path.join(subfolder, f"-{n}.txt")
                filename = os.path.join(subfolder, f"{n}.txt")
            else:
                filename = os.path.join(subfolder, f"{n}.txt")
            
            
            if os.path.exists(filename):
                print(f"文件 {n}.txt 已存在，跳过 n = {n}")
                continue
                
            if is_mod_p2:
                if os.path.exists(filenameminus):
                    print(f"文件 -{n}.txt 已存在，跳过 n = {n}")
                    continue
            
            print(f"正在处理 n = {n}")
            get(n, is_mod_p2)
        else:
            print(f"跳过无效输入: {n}")

# 使用示例
if __name__ == "__main__":
    # 处理单个数字
    lst = []
    for n in range(551):
        if info[n][2][:2] == '2.':
            lst.append(info[n][0])
    get2(lst, True)
    
    # 或者批量处理
    # get_multiple([1, 2, 3, 4, 5])
    
    # 或者处理范围
    # get_multiple(range(1, 11))  # 处理 1 到 10
