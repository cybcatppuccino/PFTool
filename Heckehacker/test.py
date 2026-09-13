import sympy as sp
import numpy as np

# 生成50x20随机整系数矩阵（-100到100）
matrix_data = np.random.randint(-100, 101, size=(300, 7))

# 创建Sympy矩阵
M = sp.Matrix(matrix_data)

print(1)
# 计算nullspace
nullspace_basis = M.nullspace()

#print(f"生成的矩阵维度: {M.shape}")
#print(f"零空间基的维度: {len(nullspace_basis)}")
#print("\n零空间基向量示例（前3个）:")
#for i, vec in enumerate(nullspace_basis[:3], 1):
#    print(f"\n基向量 {i}:")
#    sp.pprint(vec.T)  # 转置为行向量便于显示


print(1)
M.rref()
print(2)