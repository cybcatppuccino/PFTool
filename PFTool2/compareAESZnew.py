import os
from AESZ import tf
from AESZ import AESZinfolist as info
from runpari import run
from PFTool import PFO
from compareAESZ import findform2

def get(pfo, is_mod_p2=False):
    n = 114514
    newL = str(pfo.tform).replace('t', 'Theta').replace('**', '^')
    print(newL)
    
    if is_mod_p2:
        output = eval(run(newL, filename='DeformationMethodAESZmodp2.gp'))
    else:
        output = eval(run(newL, filename='DeformationMethodAESZ.gp'))
    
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



a = PFO('729*t^4*z - t^4 + 1944*t^3*z + 1944*t^2*z + 864*t*z + 144*z', False)
get(a)
#findform2(114514)