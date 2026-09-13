from readforms import formlst, formdct
import sympy
import pickle
import os

def read_and_process_polynomials(filename):
    T = sympy.symbols('T')
    processed_data = []
    
    try:
        with open(filename, 'r', encoding='utf-8') as file:
            for line in file:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                
                if line.startswith('[') and line.endswith(']'):
                    data_str = line[1:-1]
                    parts = data_str.split(',')
                    
                    if len(parts) >= 3:
                        a = int(parts[0].strip())
                        b = int(parts[1].strip())
                        f_str = parts[2].strip()
                        
                        f_poly = sympy.sympify(f_str)
                        linear_coeff = sympy.expand(f_poly).coeff(T, 1)
                        
                        processed_data.append([a, b, -int(linear_coeff)])
    
    except FileNotFoundError:
        return []
    except Exception:
        return []
    
    return processed_data

def check(file_name, bnd=15):
    lst = read_and_process_polynomials(file_name)
    lst2 = [[] for _ in range(25)]
    pr = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    for i in range(25):
        for _ in lst:
            if _[0] == pr[i]:
                lst2[i].append((_[1], _[2]))
    for name in formdct:
        form = formdct[name][0]
        checklst = []
        checkprm = 0
        for i in range(3, 25):
            prm = False
            for j in lst2[i]:
                if form[i] != None and abs(j[1]) == abs(form[i]):
                    prm = True
                    checklst.append([pr[i], j[0], j[1]])
            if prm:
                checkprm += 1
        if checkprm >= bnd:
            print(name, checkprm)
            print('data = ', str(checklst).replace('[','{').replace(']','}'))
            print('form = ', formdct[name])
            print()
    
def check2(file_name1, file_name2, bnd=14):
    pr = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    lst = read_and_process_polynomials(file_name1)
    lst2 = [[] for _ in range(25)]
    for i in range(25):
        for _ in lst:
            if _[0] == pr[i]:
                lst2[i].append((_[1], _[2]))
    lss = read_and_process_polynomials(file_name2)
    lss2 = [[None for i in range(pr[_])] for _ in range(25)]
    for i in range(25):
        for _ in lss:
            if _[0] == pr[i]:
                lss2[i][_[1]] = _[2]
    
    for pm in range(2):
        for p2 in range(-25, 8):
            for p3 in range(-9, 10):
                for p5 in range(-3, 4):
                    for p7 in range(-1, 2):
                        form = [None, None, None, None]
                        for i in range(4, 25):
                            p = pr[i]
                            form.append(lss2[i][(pow(-1, pm, p) * pow(2, p2, p) * pow(3, p3, p) * pow(5, p5, p) * pow(7, p7, p)) % p])
                        checklst = []
                        checkprm = 0
                        for i in range(5, 25):
                            prm = False
                            for j in lst2[i]:
                                if form[i] != None and abs(j[1]) == abs(form[i]):
                                    prm = True
                                    checklst.append([pr[i], j[0], j[1]])
                            if prm:
                                checkprm += 1
                        if checkprm >= bnd:
                            print((pm, p2, p3, p5, p7), checkprm)
                            print('data = ', str(checklst).replace('[','{').replace(']','}'))
                            print('form = ', form)
                            print()


def check3(file_name1, file_name2, Df, bnd=14):
    pr = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    lst = Df[file_name1]
    lst2 = [[] for _ in range(25)]
    for i in range(25):
        for _ in lst:
            if _[0] == pr[i]:
                lst2[i].append((_[1], _[2]))
    lss = Df[file_name2]
    lss2 = [[None for i in range(pr[_])] for _ in range(25)]
    for i in range(25):
        for _ in lss:
            if _[0] == pr[i]:
                lss2[i][_[1]] = _[2]
    
    for pm in range(2):
        for p2 in range(-12, 5):
            for p3 in range(-6, 4):
                for n5 in pr[2:] + [1,25,125,625,3125,49,343,2401,35,175,245,1225,121,55,77,385,169,65,91,143,289,85,119,187,221,361,95,133,209,247,323,115,161,145,203,155,185]:
                    form = [None, None]
                    for i in range(2, 25):
                        p = pr[i]
                        if n5 % p == 0:
                            form.append(None)
                        else:
                            form.append(lss2[i][(pow(-1, pm, p) * pow(2, p2, p) * pow(3, p3, p) * pow(n5, -1, p)) % p])
                    checklst = []
                    checkprm = 0
                    for i in range(5, 25):
                        prm = False
                        for j in lst2[i]:
                            if form[i] != None and abs(j[1]) == abs(form[i]):
                                prm = True
                                checklst.append([pr[i], j[0], j[1]])
                        if prm:
                            checkprm += 1
                    if checkprm >= bnd:
                        print((pm, p2, p3, n5), checkprm)
                        print('data = ', str(checklst).replace('[','{').replace(']','}'))
                        print('form = ', form)
                        print()

def get_aesz_files():
    """
    获取当前文件夹下所有以AESZ开头的txt文件名
    返回文件名列表
    """
    aesz_files = []
    # 获取当前目录下的所有文件
    for filename in os.listdir('.'):
        # 检查文件是否以AESZ开头且以.txt结尾
        if filename.startswith('AESZ') and filename.endswith('.txt'):
            aesz_files.append(filename)
    
    # 排序后返回
    return sorted(aesz_files)

Afiles = get_aesz_files()

def process_all_polynomials_dict(Af=Afiles):
    rst = dict()
    for name in Af:
        rst[name] = read_and_process_polynomials(name)
    export_to_pickle(rst)
    return rst

def export_to_pickle(data, file_name="polydata"):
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


def load_from_pickle(file_name="polydata"):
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

polydct = load_from_pickle('polydata')

def check3a(a, Af=Afiles, Df=polydct, bnd=16):
    if type(a) != type("1"):
        a2 = 'AESZ' + str(a) + '.txt'
    check(a2)
    for name in Af:
        if name != a2:
            print(a2, name)
            check3(a2, name, Df, bnd=bnd)

#check3a(11, polydct)

#check3('AESZ4.txt','AESZ29.txt', 16)

'''
for A1 in range(34, 35):
    for A2 in range(28, 30):
        if A2 != A1:
            print(A1, A2)
            check2('AESZ' + str(A1) + '.txt', 'AESZ' + str(A2) + '.txt')
'''
#check('AESZ51.txt')