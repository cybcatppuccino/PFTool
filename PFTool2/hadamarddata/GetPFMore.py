from GetPFRaw import rawdata22
import PFTool2

def get(k):
    raw = rawdata22[k]
    pfo = PFTool2.PFO(raw[4])
    local = pfo.calclocalexp2()
    return raw + (list((x[0],x[2]) for x in local), pfo.discriminant)

import pickle
import os

# 全局变量存储结果
rawlist = []

def load_rawlist():
    """加载或初始化rawlist"""
    global rawlist
    if os.path.exists('raw2.pickle'):
        with open('raw2.pickle', 'rb') as f:
            rawlist = pickle.load(f)
        print("已加载现有数据")
    else:
        rawlist = [None] * 357
        save_rawlist()
        print("已创建新的空数据文件")

def save_rawlist():
    """保存rawlist到pickle文件"""
    with open('raw2.pickle', 'wb') as f:
        pickle.dump(rawlist, f)

def compute_next():
    """计算下一个未完成的任务"""
    global rawlist
    for k in range(357):
        if rawlist[k] is None:
            print(f"正在计算 get({k})...")
            result = get(k)  # 调用已有的get函数
            rawlist[k] = result
            save_rawlist()  # 立即保存
            print(f"get({k}) 计算完成并已保存")
            return True  # 表示还有任务可以做
    return False  # 表示所有任务都完成了

def main():
    """主函数：循环计算直到所有任务完成"""
    load_rawlist()
    
    while True:
        if not compute_next():
            print("所有计算任务已完成！")
            break
    
    print("主程序执行完毕")

def get_rawlist():
    """随时调用rawlist结果"""
    global rawlist
    if not rawlist:
        load_rawlist()
    return rawlist

def get_result(k):
    """获取特定索引的结果"""
    if 0 <= k < 356:
        results = get_rawlist()
        return results[k]
    else:
        raise IndexError("索引超出范围，k应在0-339之间")

# 示例用法：
# main()  # 开始计算所有未完成的任务
# results = get_rawlist()  # 获取所有结果
# single_result = get_result(100)  # 获取第100个结果

def tr(indic):
    l = list()
    for i in indic:
        l += [i] * int(indic[i])
    l.sort()
    return list(str(a) for a in l)

results = get_rawlist()
results2 = []
for res in results:
    r5, r6 = res[5], res[6]
    results2.append( res[:5] + (list((str(a[0]), tr(a[1])) for a in r5), str(r6).replace('**', '^')) )
    