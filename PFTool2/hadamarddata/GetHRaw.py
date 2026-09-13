from fractions import Fraction

def parse_original_file(filename='original.txt'):
    result = []
    
    with open(filename, 'r', encoding='utf-8') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
                
            parts = line.split('&')
            if len(parts) == 3:
                # 解析第一个三元组
                x_vals = parts[0].strip().strip('()').split(',')
                X = tuple(Fraction(x.strip()) for x in x_vals)
                
                # 解析第二个三元组
                y_vals = parts[1].strip().strip('()').split(',')
                Y = tuple(Fraction(y.strip()) for y in y_vals)
                
                # 解析第三个部分（字符串，去除空格）
                Z = parts[2].strip().replace(' ', '').replace('{', '').replace('}', '').replace('\\', '').replace('mathsf', '').replace('text', '').replace('cdot', '*')
                
                result.append((X, Y, Z))
    
    return result

rawdata = parse_original_file('original.txt')
rawdata12 = parse_original_file('original2.txt')