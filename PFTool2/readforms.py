import csv
import ast  # for literal_eval to parse the array

def all_equal(collection):
    first_element = collection[0]
    return all(element == first_element for element in collection)

def extract_data(filename):
    results = []
    with open(filename, 'r', newline='', encoding='utf-8') as file:
        reader = csv.reader(file, delimiter='\t')
        for row in reader:
            if not row:  # skip empty lines
                continue
            first_field = row[0]
            if not first_field.startswith('"2.K.') and not first_field.startswith('2.K.'):
                # Check if it starts with 2.K., with or without quotes
                continue
            
            # Remove surrounding quotes if present
            if first_field.startswith('"') and first_field.endswith('"'):
                first_field = first_field[1:-1]
            
            # Now first_field should be like "2.K.13.3.0.a.a"
            # Find the array field
            array_str = None
            array_index = -1
            for i, field in enumerate(row):
                if field.startswith('[[') or field.startswith('"[['):
                    # Might have quotes
                    if field.startswith('"') and field.endswith('"'):
                        field = field[1:-1]
                    if field.startswith('[['):
                        array_str = field
                        array_index = i
                        break
            if array_str is None:
                # Array not found, skip this line
                continue
            
            # Parse the array string to list
            try:
                array_str = array_str.replace('NULL', 'None')
                array_str = ast.literal_eval(array_str)
                if all_equal(array_str):
                    array_str = array_str[0]
            except:
                # If parsing fails, skip
                continue
            
            # Now, after array, get the integer and letter
            # Check if there are enough fields
            if array_index + 4 >= len(row):
                continue
            
            int_str = row[array_index + 1]
            # Remove quotes if present
            if int_str.startswith('"') and int_str.endswith('"'):
                int_str = int_str[1:-1]
            try:
                integer_val = int(int_str)
            except:
                integer_val = None  # or skip
            
            # Skip the empty list field: row[array_index + 2] should be "[]" or similar, but we don't need it
            
            letter_str = row[array_index + 3]
            if letter_str.startswith('"') and letter_str.endswith('"'):
                letter_str = letter_str[1:-1]
            letter_val = letter_str  # should be a single letter like "P"
            
            # Ignore the empty string field: row[array_index + 4]
            
            # Append to results
            results.append([first_field, array_str, integer_val, letter_val])
    
    return results

'''
filename = 'newforms.txt'
data = extract_data(filename)
datadict = dict()
for item in data:
    newname = item[0].replace('2.K.','').replace('3.0.a.','')
    if newname in datadict:
        print(newname, ' exists!')
    datadict[newname] = item[1:]
'''

import pickle
import os

# 导出字典为pickle文件
def export_to_pickle(data, file_name="formdata"):
    try:
        # 确保文件名以.pkl结尾
        if not file_name.endswith('.pkl'):
            file_name += '.pkl'
        
        # 写入pickle文件
        with open(file_name, 'wb') as f:
            pickle.dump(data, f)
        print(f"数据已成功保存到 {os.path.abspath(file_name)}")
    except Exception as e:
        print(f"保存失败: {e}")

# 从pickle文件读取数据
def load_from_pickle(file_name="formdata"):
    try:
        # 确保文件名以.pkl结尾
        if not file_name.endswith('.pkl'):
            file_name += '.pkl'
        
        # 检查文件是否存在
        if not os.path.exists(file_name):
            return None
        
        # 读取pickle文件
        with open(file_name, 'rb') as f:
            data = pickle.load(f)
        print(f"数据已成功从 {os.path.abspath(file_name)} 加载")
        return data
    except Exception as e:
        print(f"加载失败: {e}")
        return None
    
formlst, formdct = load_from_pickle()

def levelname(instr):
    parts = instr.split('.')
    return int(parts[0]), parts[1]