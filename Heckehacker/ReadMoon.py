def makedict():
    f = open('moonshine.dat', 'r', encoding = 'utf-8' )
    instr = f.read()
    inlst = instr.splitlines()
    moondict = dict()
    for term in inlst:
        termlst = term.split('\t')
        name = termlst[0]
        num = int(termlst[1])
        coeff = int(termlst[2])
        if num > 200:
            break
        if num == 1:
            moondict[name] = [coeff]
        else:
            moondict[name].append(coeff)
    return moondict

import pickle
import os
import sympy

# 导出字典为pickle文件
def export_to_pickle(data, file_name="moondata"):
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
def load_from_pickle(file_name="moondata"):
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
    
moondict = load_from_pickle()
seqdict = dict()
from LSTool import LS
for term in moondict:
    seqdict[term] = LS([1,0] + moondict[term], -1)

keys = ['1A', '2A', '2B', '3A', '3B', '3C', '4A', '4B', '4C', '4D',
        '5A', '5B', '6A', '6B', '6C', '6D', '6E', '6F', '7A', '7B',
        '8A', '8B', '8C', '8D', '8E', '8F', '9A', '9B', '10A', '10B',
        '10C', '10D', '10E', '11A', '12A', '12B', '12C', '12D', '12E',
        '12F', '12G', '12H', '12I', '12J', '13A', '13B', '14A', '14B',
        '14C', '15A', '15B', '15C', '15D', '16A', '16B', '16C', '17A',
        '18A', '18B', '18C', '18D', '18E', '19A', '20A', '20B', '20C',
        '20D', '20E', '20F', '21A', '21B', '21C', '21D', '22A', '22B',
        '23AB', '24A', '24B', '24C', '24D', '24E', '24F', '24G', '24H',
        '24I', '24J', '25A', '26A', '26B', '27A', '27B', '28A', '28B',
        '28C', '28D', '29A', '30A', '30B', '30C', '30D', '30E', '30F',
        '30G', '31AB', '32A', '32B', '33A', '33B', '34A', '35A', '35B',
        '36A', '36B', '36C', '36D', '38A', '39A', '39B', '39CD', '40A',
        '40B', '40CD', '41A', '42A', '42B', '42C', '42D', '44AB', '45A',
        '46AB', '46CD', '47AB', '48A', '50A', '51A', '52A', '52B', '54A',
        '55A', '56A', '56BC', '57A', '59AB', '60A', '60B', '60C', '60D',
        '60E', '60F', '62AB', '66A', '66B', '68A', '69AB', '70A', '70B',
        '71AB', '78A', '78BC', '84A', '84B', '84C', '87AB', '88AB', '92AB',
        '93AB', '94AB', '95AB', '104AB', '105A', '110A', '119AB']

def checkalg(inp, a, b, qpowlist = [1,2,3,4,6]):
    reslst = []
    for _ in seqdict:
        for qp in qpowlist:
            tst = (seqdict[_].qpow(qp)).setprec(len(inp.seq)+1)
            res = inp.calcalg2(tst,a,b)
            if res != None:
                print('-' * 50)
                print('Hauptmodul G = ' + _+'(q^'+str(qp)+')', "      Deg(F,G):", (res[2], res[3]),
                      '\n\nEquation:', str(res[0]).replace('**','^'))
                reslst.append((_, qp) + res)
    print('-'*50)
    return reslst

def checkalg2(inp, a, b, qpowlist = [1,2,3,4,6]):
    reslst = []
    for _ in seqdict:
        for qp in qpowlist:
            tst = (seqdict[_].qpow(qp)).setprec(len(inp.seq)+1)
            res = inp.calcalg2(tst,a,b)
            if res != None:
                print('-' * 50)
                print('Hauptmodul G = ' + _+'(q^'+str(qp)+')', "      Deg(F,G):", (res[2], res[3]),
                      '\n\nEquation:', str(res[0]).replace('**','^'))
                reslst.append((_, qp) + res)
    reslst2 = []
    inp = inp.copy().qmul(sympy.Integer(-1))
    for _ in seqdict:
        for qp in qpowlist:
            tst = (seqdict[_].qpow(qp)).setprec(len(inp.seq)+1)
            res = inp.calcalg2(tst,a,b)
            if res != None:
                print('-' * 50)
                print('Hauptmodul G = ' + _+'(q^'+str(qp)+')', "      Deg(F(-q),G):", (res[2], res[3]),
                      '\n\nEquation:', str(res[0]).replace('**','^'))
                reslst2.append((_, qp) + res)
    print('-'*50)
    return (reslst, reslst2)


if __name__ == "__main__":
    #j1 = seqdict['1A'] + 744
    #print(j1.qpow(2).setprec(20).calcalg2(j1, 3,3))
    #checkalg2(seqdict['6E'],1,3,[1])
    pass
