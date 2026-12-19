# 排斥型 Lieb–Liniger 气体的局域关联

[English](README.md) · [主稿](papers/identity/identity.pdf) · [高阶稿](papers/high-order/high-order.pdf)

**研究草稿 · v0.1.0 · 2026 年 12 月 19 日**  
**Credit owner：6.3Astra**

本仓库包含两份相互衔接的理论研究稿。第一份处理两种既有局域关联公式之间的任意阶代数恒等式。第二份在此基础上研究物理后果和高阶极限。

稿件尚未经过同行评审。引用新结果前，请先阅读其适用范围和局限。

## 研究问题

对于密度 n、排斥耦合 c > 0 及 γ = c/n，定义 gₖ = ⟨(Ψ†)ᵏΨᵏ⟩/nᵏ。它衡量 k 个玻色子在同一点重合的关联，并进入短区间粒子数统计和局域损失率。

Lieb–Liniger 模型的 2026 年综述将 Pozsgay 的 XXZ 标度极限公式与 Bastianello–Piroli 的非相对论 sinh-Gordon 递推之间的代数联系列为开放问题。第一份稿件尝试解决这一问题。截止 2026 年 12 月 19 日的文献与引文检索中，未发现后续的一般性解答。检索结果说明研究范围，不能证明优先权。

## 第一层——证明公式恒等式

对填充函数 0 ≤ f ≤ 1，定义 dμ(p) = f(p)dp/(2π)、Φ(p,q) = 2c/[c²+(p−q)²]、Γ(p,q) = 2(p−q)/[c²+(p−q)²]。令 Kθ = cos(θ)Φ + sin(θ)Γ，u = 2[1−cos(θ)]/c。第一份稿件推导共同生成函数

$$
\mathcal G(u)=\frac{\det(I-K_\theta)}{\det(I-\Phi)}
=\sum_{k\ge 0}\frac{n^k g_k}{(k!)^2}u^k,\qquad g_0=1.
$$

证明路线是有限维列替换行列式、Cauchy–Vandermonde 恒等式、留数归纳和 Fredholm 极限。对扭转行列式求导后，交换子迹消失，剩下的秩一项生成 Bastianello–Piroli 递推。适用条件和矩条件详见论文。

- [主稿 PDF](papers/identity/identity.pdf)
- [主稿 LaTeX 源码](papers/identity/)

## 第二层——物理推广

主稿第 1–3 节完成恒等式证明。第 4 节起，谱分解给出单一填充态下的关联上界

$$
g_k\le k!\left(\frac{g_2}{2}\right)^{k-1},\qquad k\ge 2.
$$

高阶稿先取热力学极限，再令 $k$ 增大。在固定密度和排斥耦合下，$-\log g_k$ 在基态按 $k^2$ 增长，在固定正温下按 $k^{5/3}$ 增长。两篇稿件还讨论以下问题。

- 正谱乘积及多体关联间的不等式
- 固定密度下的低温响应，包括 T² 曲率项
- 每个固定阶数下的弱耦合行为
- 基态和有限温度下的大阶渐近
- 温度随阶数 k 缩放时的过渡区
- 代数快度尾与相互作用淬火后的局域关联

第二份稿件还给出强耦合凝聚态淬火的联合极限定理。该证明以及高阶涨落分析中的精细环节需要独立专家复核。

- [高阶稿 PDF](papers/high-order/high-order.pdf)
- [高阶稿 LaTeX 源码](papers/high-order/)

## 证据与局限

精确有理数测试比较了有限维行列式、积分和递推公式。另有标记插入公式测试。独立实现的高精度递推用于若干状态下的数值对照。仓库中的 CSV 记录精度、网格和有限尺寸比较。

数值核验可发现实现或归一化错误，不能替代连续极限或渐近定理的证明。所有新数学结论仍是未经同行评审的研究草稿。有限文献检索也不能保证优先权。

## 复现

环境使用 Python 3.13，依赖版本见 requirements.txt。

    python -m pip install -r requirements.txt
    python -B scripts/check_exact.py
    python -B scripts/check_insertions.py
    python -B scripts/reference_mp.py

耗时较长的数值检验位于 scripts/validate_fixed.py、scripts/ground_large.py、scripts/validate_large.py 和 scripts/check_quench.py。它们可能运行较久，并会在 data/ 下更新 CSV。论文可用包含 lmodern、amsmath、amsthm、mathtools、microtype、hyperref 与 cleveref 的 LaTeX 环境编译。

## 文献

开放问题的出处和使用的既有公式见 [LITERATURE.md](LITERATURE.md)。机器可读引文记录见 [CITATION.cff](CITATION.cff)。

## Credit 与许可

本项目的 credit owner 为 **6.3Astra**。研究草拟和数值开发使用 AI 辅助。项目负责人需对结果负责，所有结论都需要独立科学审查。

代码采用 MIT 许可。论文和派生数值表采用 CC BY 4.0。详见 [LICENSE](LICENSE) 与 [LICENSE-PAPERS.md](LICENSE-PAPERS.md)。

在各论文源码目录中连续运行两次 `pdflatex main.tex`。
