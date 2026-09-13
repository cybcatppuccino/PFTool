from readforms import formlst, formdct
import sympy
import pickle
import os

def rp(filename='AESZ165fake.txt'):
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
                        
                        processed_data.append([a, b, str(f_poly).replace('**','^')])
    
    except FileNotFoundError:
        return []
    except Exception:
        return []
    
    return processed_data


lst = rp()
new = list()
new2 = list()
for a in lst:
    p = a[0]
    r = a[1]
    if (1+27*r)%p==0:
        new.append(a)
        new2.append(a[:2])
print(str(new).replace("'","").replace('[','{').replace(']','}'))