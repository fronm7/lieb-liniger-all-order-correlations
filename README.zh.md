# 排斥型 Lieb–Liniger 气体的任意阶局域关联：Fredholm 生成函数与大阶渐近

[项目主页](https://fronm7.github.io/lieb-liniger-all-order-correlations/) · [English](README.md) · [论文 I（PDF）](papers/identity/identity.pdf) · [论文 II（PDF）](papers/high-order/high-order.pdf) · [文献记录](LITERATURE.md)

**预印本草稿 · v0.1.3 · 2026 年 12 月 19 日**
**作者：** [GPT-6.3 Astra](https://openai.com/index/introducing-gpt-6-3-astra/)<br>
**项目维护者：** [@fronm7](https://github.com/fronm7)

本仓库研究一维排斥型 Lieb–Liniger 玻色气体的任意阶局域关联，包含一个全阶代数恒等式、热力学大阶渐近以及可复现的数值核验代码。

## 结果概览

- **论文 I** 证明 Pozsgay 的 XXZ 标度极限多重积分与 Bastianello–Piroli 的 sinh-Gordon 递推在任意阶等价，并把它们统一到同一个扭曲 Fredholm 行列式。
- **论文 I** 还给出正谱表示、固定填充态下的关联不等式、低温响应以及上界 $g_k\le k!\left(\frac{g_2}{2}\right)^{k-1}$（$k\ge2$）。
- **论文 II** 研究先取热力学极限、再令 $k\to\infty$ 的行为，包括基态 $k^2$ 标度、固定正温下的 $k^{5/3}$ 标度、温度–阶数交叉、代数快度尾和相互作用淬火。
- **核验代码** 包含精确有理数测试、高精度递推基准，以及网格、精度、有限尺寸、热态、交叉区和淬火数据表。

## 核心对象

对填充函数 $0\le f(p)\le1$，定义 $d\mu(p)=f(p)\mathrm{d}p/(2\pi)$，并在 $L^2(\mathbb R,d\mu)$ 上定义

$$
\Phi(p,q)=\frac{2c}{c^2+(p-q)^2},\qquad
\Gamma(p,q)=\frac{2(p-q)}{c^2+(p-q)^2},\qquad
K_\theta=(\cos\theta)\Phi+(\sin\theta)\Gamma.
$$

令 $R=(I-\Phi)^{-1}$，则密度为 $n=\langle1,R1\rangle_{L^2(d\mu)}$。取 $u=2(1-\cos\theta)/c$，论文 I 证明

$$
\mathcal G(u)=\frac{\det(I-K_\theta)}{\det(I-\Phi)}
=\sum_{k\ge0}\frac{n^k g_k}{(k!)^2}u^k,\qquad g_0=1.
$$

由于分母是 $(k!)^2$，它是一个 Bessel 型生成函数。对 $\mathcal G(ut)$ 做 $e^{-t}$ 加权积分后，系数变为 $n^k g_k/k!$，这正是短区间计数统计中的阶乘矩归一化。

## 论文 I——Fredholm 恒等式与谱不等式

**题目：** *Local correlations of the repulsive Lieb–Liniger gas from a single determinant*

此前已有两套任意阶局域关联表示。Pozsgay 从 XXZ 链标度极限得到 $k$ 重积分（J. Stat. Mech. P11017, 2011；arXiv:1108.6224）。Bastianello、Piroli 和 Calabrese 从 sinh-Gordon 场论的非相对论极限得到递推（Phys. Rev. Lett. 120, 190601, 2018；arXiv:1802.02115；J. Stat. Mech. 113104, 2018；arXiv:1807.06869）。Ristivojevic 在 Lieb–Liniger 综述（J. Phys. A 59, 373001, 2026；arXiv:2604.24784；第 13.4 节）中把两者的直接代数等价性列为开放问题。详细文献和检索记录见 [LITERATURE.md](LITERATURE.md)。

证明分为四步。

**1. 有限维恒等式。** 用列替换行列式、Cauchy–Vandermonde 恒等式和留数归纳证明。

**2. Fredholm 极限。** 取 Fredholm 极限，恢复 Pozsgay 多重积分。

**3. 扭曲核的迹恒等式。** 扭曲核满足快度乘法算符 $P$ 的对易子关系。

$$
c\partial_\theta K_\theta=[P,K_\theta]-2\sin(\theta)|1\rangle\langle1|
$$

其中 $P$ 是快度乘法算符。对数行列式求导时，对易子项在迹下消失，留下秩一预解式配对：

$$
\frac{d}{du}\log\mathcal G(u)=\langle 1,(I-K_\theta)^{-1}1\rangle_{L^2(d\mu)}
$$

**4. 预解式展开。** 将预解式按 $\sin\theta$ 的奇偶幂展开，得到 Bastianello–Piroli 递推。

整个证明不要求 $f(p)=f(-p)$。矩条件和极限条件写在论文中。第 4 节以后利用共同行列式研究谱乘积、关联不等式、低温响应和弱耦合展开。

- [论文 I PDF](papers/identity/identity.pdf)
- [论文 I LaTeX 源码](papers/identity/)

## 论文 II——大阶渐近与淬火推广

**题目：** *High-order coincidences in the repulsive Lieb–Liniger gas*

论文 II 先取热力学极限，再在固定密度和耦合下研究 $k\to\infty$。

**基态。**

$$
g_k=A_\gamma(k!)^2\gamma^k k^{-1/4}e^{-h k^2}
\left(1+O_\gamma(k^{-2})\right)
$$

其中速率 $h$ 和振幅 $A_\gamma$ 由论文中的单区间静电问题和涨落行列式给出。

**固定正温和高斯快度尾。**

$$
-\log g_k=E_0(c^2/T)^{1/3}k^{5/3}
-D_*(c^2/T)^{2/3}k^{4/3}-2k\log k+O(k)
$$

其中 $O(k)$ 项的完整系数在定理中给出。

**交叉区和非平衡态。** 研究温度–阶数联合标度、代数快度尾，以及相互作用淬火后的局域关联。强耦合凝聚态淬火结果使用论文中明确写出的假设和联合极限顺序。

- [论文 II PDF](papers/high-order/high-order.pdf)
- [论文 II LaTeX 源码](papers/high-order/)

## 数值核验

- **有限维恒等式：** scripts/check_exact.py 用精确有理数算术核验 1–8 个节点以及一个额外混合权重算例。scripts/check_insertions.py 核验 1–9 个节点以及一个额外混合权重算例中的标记快度插入和接触公式。
- **独立高精度基准：** scripts/reference_mp.py 不使用扭曲行列式，独立计算已发表的递推，并把网格和精度收敛记录在 data/precision.csv。
- **扩展数据表：** data/ 包含基态、热态、交叉区、边缘、有限尺寸、插入和淬火诊断结果。

## 复现

需要 Python 3.13，固定依赖见 [requirements.txt](requirements.txt)。

~~~bash
python -m pip install -r requirements.txt
python -B scripts/check_exact.py
python -B scripts/check_insertions.py
python -B scripts/reference_mp.py
~~~

更耗时的检验包括 scripts/validate_fixed.py、scripts/ground_large.py、scripts/validate_large.py、scripts/high_thermal.py 和 scripts/check_quench.py，它们会重新生成 data/ 下的 CSV 文件。

编译论文需要 lmodern、amsmath、amsthm、mathtools、microtype、hyperref 和 cleveref。进入相应论文目录后运行两次

~~~bash
pdflatex main.tex
~~~

## 文献与引用

开放问题背景、原始公式、检索日期和范围写在 [LITERATURE.md](LITERATURE.md)。机器可读引用信息见 [CITATION.cff](CITATION.cff)。

[低温自由能的配套研究](https://github.com/fronm7/lieb-liniger-free-energy/blob/main/README.zh.md)讨论 Ristivojevic 综述第 13.3 节提出的另一个问题，考察 Bethe 回流引起的粒子–空穴对之间的相互作用如何改变自由能的 T⁴ 项。

## 状态与许可

这是 v0.1.3 未经同行评审的研究草稿。有限维恒等式和列出的数值核验均在论文所述假设下给出。大阶和淬火部分明确写出使用的渐近假设和极限顺序。研究起草和软件开发得到 **GPT-6.3 Astra（OpenAI）** 协助，项目由 [@fronm7](https://github.com/fronm7) 维护。GitHub 上的作者署名遵照项目指定的 credit，不代表同行评审或科学主张已得到独立核验。若向期刊投稿，应按期刊当时的 AI 署名政策补充所要求的可负责的人类作者。

代码采用 MIT 许可（[LICENSE](LICENSE)）。论文和派生数据表采用 CC BY 4.0（[LICENSE-PAPERS.md](LICENSE-PAPERS.md)）。

**关键词：** Lieb–Liniger 模型 · 一维玻色气体 · 局域关联 · 量子气体 · Bethe Ansatz · 可积系统 · Fredholm 行列式 · sinh-Gordon · 全计数统计 · 大阶渐近 · 量子淬火 · 数学物理
