from compareAESZ import findformdct
from readforms import formlst, formdct
from fractions import Fraction
import csv

def sort_form_key(key):
    """排序form的key"""
    parts = key.split('.')
    main_num = int(parts[0])
    sub_part = parts[1] if len(parts) > 1 else ""
    return (main_num, sub_part)

def sort_aesz_key(aesz):
    """排序AESZ"""
    parts = aesz.split('.')
    main_num = int(parts[0])
    sub_num = int(parts[1]) if len(parts) > 1 else 0
    return (main_num, sub_num)

def beautify_output_to_csv(data, filename='findformdata.csv'):
    """
    将字典数据美化输出到CSV文件
    """
    # 准备数据列表
    rows = []
    
    # 添加表头
    rows.append(['Form', 'AESZ', 'Point', 'IsTwist'])
    
    # 按照form排序
    sorted_forms = sorted(data.keys(), key=sort_form_key)
    
    for form in sorted_forms:
        items = data[form]
        # 按照AESZ排序
        sorted_items = sorted(items, key=lambda x: sort_aesz_key(x[1]))
        
        for i, item in enumerate(sorted_items):
            row = [
                form + ' [' + str(formdct[form][1]) + ',' + str(formdct[form][2]) + ']' if i == 0 else '',  # 只在第一个item显示form
                '"' + str(item[1]) + '"',
                ('z* = ' if item[4] == 1 else 'z*+z** = ') + str(item[2].numerator) + '/' + str(item[2].denominator),
                'Yes' if item[5] else 'No'
            ]
            rows.append(row)
    
    # 写入CSV文件
    with open(filename, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerows(rows)
    
    print(f"数据已保存到 {filename}")

    
beautify_output_to_csv(findformdct, filename='findformdata.csv')