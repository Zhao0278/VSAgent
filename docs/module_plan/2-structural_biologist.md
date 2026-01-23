## 模块2：结构专家 —— 搜索结构 + 构建结构


![alt text](../figs/image-2.png)


### 功能模块list
1. 从Uniprot检索蛋白：输入蛋白名称，输出 蛋白sequence + PDB ID列表 + 结构描述 ❓ ———— 改正：不一定是human
2. 从RCSB PDB检索PDB：输入PDB ID列表，输出 PDB内容描述列表（来源文献、实体列表、序列范围...） 🈶
3. PDB选择器：输入 PDB内容描述列表 + critical ligand对应的通路，返回 best PDB ID 🈶
4. 蛋白质结构构建器：输入 PDB ID + 蛋白sequence + 结构描述，输出 干净的本地蛋白pdb文件 + 对齐的本地蛋白结构描述 ❓ ———— 添加描述
5. critical ligand构建器：输入 critical ligand名称，返回SMILES + sdf文件 🈶

