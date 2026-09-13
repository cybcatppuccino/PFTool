import re
from fractions import Fraction
import ast

def process_mathematica_output():
    # 读取文件内容
    with open('out.txt', 'r', encoding='utf-8') as f:
        content = f.read()
    
    # 移除行尾的反斜杠和换行符，合并成一行
    content = content.replace('\\\n', '').replace('\n', '')
    
    # 找到所有 {a,b,c,f} 格式的项
    pattern = r'\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\}'
    matches = re.findall(pattern, content)
    
    results = []
    
    for match in matches:
        # 去掉最外层的大括号
        inner_content = match[1:-1]
        
        # 简单按逗号分割（假设前3个元素不包含复杂嵌套）
        parts = inner_content.split(',', 3)  # 最多分割成4部分
        
        if len(parts) == 4:
            a, b, c, f = parts
            
            # 清理空格
            a = Fraction(a.strip())
            b = int(b.strip())
            c = int(c.strip())
            f = f.strip().replace(' ', '')
            
            results.append((a, b, c, f))
    
    # 保存结果到Python文件
    with open('result.py', 'w', encoding='utf-8') as f:
        f.write('data = ')
        f.write(str(results))
    
    return results

def process_mathematica_output2():
    # 读取文件内容
    with open('out3.txt', 'r', encoding='utf-8') as f:
        content = f.read()
    
    # 移除行尾的反斜杠和换行符，合并成一行
    content = content.replace('\\\n', '').replace('\n', '')
    
    # 找到所有 {a,b,c,f} 格式的项
    pattern = r'\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\}'
    matches = re.findall(pattern, content)
    
    results = []
    
    for match in matches:
        # 去掉最外层的大括号
        inner_content = match[1:-1]
        
        # 简单按逗号分割（假设前3个元素不包含复杂嵌套）
        parts = inner_content.split(',', 4)  # 最多分割成4部分
        
        if len(parts) == 5:
            a, b, c, d, f = parts
            
            # 清理空格
            a = Fraction(a.strip())
            b = Fraction(b.strip())
            c = int(c.strip())
            d = int(d.strip())
            f = f.strip().replace(' ', '')
            
            results.append((a, b, c, d, f))
    
    # 保存结果到Python文件
    with open('result.py', 'w', encoding='utf-8') as f:
        f.write('data = ')
        f.write(str(results))
    
    return results

rawdata2 = process_mathematica_output()
rawdata22 = process_mathematica_output2()

if __name__ == "__main__":
    ou = "{"
    for item in rawdata22:
        ou += '{' + str(item[0]) + ',' + str(item[1]) + ',' + str(item[2]) + ',' + str(item[3]) + ',' + str(item[4]) + '},'
    ou = ou[:-1] + '}'