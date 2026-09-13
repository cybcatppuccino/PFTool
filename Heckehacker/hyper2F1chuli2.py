import sys
import re

def process_input():
    results = []
    
    for line in sys.stdin:
        line = line.strip()
        
        # 检查是否是结束标记
        if line == '0':
            break
            
        # 忽略空行和Progress行
        if not line or line.startswith('Progress:'):
            continue
            
        # 检查是否是数组行（以[开头）
        if line.startswith('['):
            # 确保行以]结尾，并且格式正确
            if line.endswith('],') or (line.endswith(']') and ',' not in line):
                # 如果没有逗号，添加逗号
                if line.endswith(']'):
                    line = line[:-1] + '],'
                results.append(line)
            elif ',' in line and line.endswith(','):
                # 已经有逗号了
                results.append(line)
    
    ou = ''
    # 统一输出所有结果
    for result in results:
        ou += result
    return ou

if __name__ == '__main__':
    ou = process_input()
    print(ou)
