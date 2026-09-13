import subprocess
import os

L = "Theta^4 - 2*z*(248*Theta^4 + 62*Theta^3 + 23*Theta^2 - 8*Theta - 6) + 2^2*z^2*(24792*Theta^4 + 12396*Theta^3 + 5153*Theta^2 + 704*Theta + 1126) - 2^2*z^3*(2549440*Theta^4 + 1912080*Theta^3 + 882790*Theta^2 + 230890*Theta + 21527) + 2^3*z^4*(71646752*Theta^4 + 71646752*Theta^3 + 36508992*Theta^2 + 8176202*Theta - 785881) - 2^4*3*z^5*(367119360*Theta^4 + 458899200*Theta^3 + 256824520*Theta^2 + 54290940*Theta + 1905253) + 2^4*3^2*z^6*(2056347648*Theta^4 + 3084521472*Theta^3 + 1880419968*Theta^2 + 499802112*Theta + 140357665) - 2^9*3^5*z^7*(20570112*Theta^4 + 35997696*Theta^3 + 23709888*Theta^2 + 7437024*Theta + 640447) + 2^12*3^8*z^8*(24*Theta + 5)*(24*Theta + 11)*(24*Theta + 13)*(24*Theta + 19)"

def modify_gp_file_L_value(gp_filename, new_L_value):
    """
    直接修改 GP 文件中 L 的定义
    
    Args:
        gp_filename: GP 文件名
        new_L_value: 新的 L 值（字符串形式）
    """
    try:
        # 读取原文件
        with open(gp_filename, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # 寻找 "\\ Define L" 注释
        for i, line in enumerate(lines):
            if "\\ Define L" in line:
                # 修改下一行的 L 定义
                if i + 1 < len(lines):
                    lines[i + 1] = "L = " + new_L_value + ";\n"
                break
        
        # 写回文件
        with open(gp_filename, 'w', encoding='utf-8') as f:
            f.writelines(lines)
        
        return True
        
    except Exception as e:
        return False
    


# 实际安装路径
gp_path = r"D:\Pari64-2-17-0\gp.exe"


def run(L0, filename='DeformationMethodAESZ.gp'):
    timelimit = 120
    modify_gp_file_L_value(filename, L0)
    try:
        result = subprocess.run([gp_path, '-f', '-q', filename],
                               capture_output=True,
                               text=True,
                               check=False,
                               timeout=timelimit)
        
        output_string = result.stdout
        error_string = result.stderr
    except subprocess.TimeoutExpired:
        print(f"处理 L0 = {L0} 时超时，但程序继续运行")
        return "[]"  # 返回空字符串或其他默认值
    except FileNotFoundError:
        print("找不到 gp.exe，请检查路径是否正确")
        return "[]"
    return output_string
