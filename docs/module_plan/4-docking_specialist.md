## 模块4：对接专家 —— 对接+排序


![alt text](../figs/image-4.png)


### 功能模块list
1. 对接模块：输入 best pocket + 蛋白文件 + ligand（药物/critical ligand），输出 对接后的pdbqt文件 + 结合能 🈶
2. 相似度比较：输入 药物SMILES + critical ligand SMILES，输出相似度排行 🈶
3. 冲突比较：输入 药物对接后的pdbqt文件 + critical ligand对接后的pdbqt文件，输出冲突分数 🈶
4. 综合推荐器：输入3/4种排名，输出推荐的top-K药物 + 置信度打分