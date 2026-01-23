## 模块1：通路专家 —— 搜索通路


![alt text](../figs/image-1.png)


### 功能模块list
1. 搜索 Reactome：输入蛋白名称，返回 所有Reactions 🈶
2. 搜索 PubMed：输入蛋白名称，返回 N篇文章（全文）  ❓ ———— debug / 使用现有的mcp代替
3. 全通路构建器：输入蛋白的所有Reactions，返回 通路链
4. RAG Agent：输入 蛋白的N篇文章 + 疾病名，返回 疾病相关知识 🈶
5. Critical ligand提取和通路提炼：输入 通路链 + 疾病相关知识，返回 critical ligand名称 + 提炼的通路（各物质如何在通路上各司其职，包括critical ligand对应的通路）


### 细节
##### 5. Critical ligand提取和通路提炼
禁止将GT药物作为critical ligand：返回名称前，与GT药物对比一遍，如果出现相同则拒绝这一次提取