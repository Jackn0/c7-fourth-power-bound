# Lean 证明到了哪一步

最终入口是 [Seal.lean](../../lean/Seal.lean) 的 Seal111.asWords。它在**给定 Inventory** 时推出每个合法四维码至多 110 个四元组。Seal111.bound 还给五维上界 385。程序枚举支持这五项前提，未在内核构造 Inventory 的证明项。故本轮属于计算机辅助证明，加上部分 Lean 核验，尚未形成一份从空前提开始的 Lean 证明。

## 五项前提

|Inventory 字段|需要的有限事实|Lean 外证据|
|---|---|---|
|noSmallTile|二维 10 点三对窗和 4 点单层无法拼成三维 34 点|[无输入小程序](../main/THREEPAIRS.md)，另有[独立计数](../main/ATLAS.md)|
|zero|四方向各五张 32 的相容图不存在|[零满](../k0/PURE.md)|
|single|一张 33 和另三方向各五张 32 的相容图不存在|[单满](../k1/bare/METHOD.md)|
|pair|两方向各一张 33 和另两方向各五张 32 的相容图不存在|[双满](../main/TWIN.md)|
|multiCover|至少三满轴时，每个合格图族的可容位置可经一个单射送入 26 份表之一的可容位置|[加权筛法和剩余域](../main/MULTI.md)，[重放](../../docs/REPRODUCE.md)|

这里的单射可取选定根窗时的全局坐标置换和平移反射。每张实际图的交面、分数和位置许可关系同时变换。重筛后留下的全部图给出该表各位置可用的最高分，表中不要求某一个位置选用的图也能供其他位置使用。这就解释了 multiCover 的方向。尚未在 Lean 内核核实三维代表表的完备性、对称化与排序程序、GPU 和 CPU 筛选及整数表的提取过程。

## 内核已核部分

|文件|声明数|内容|
|---|---:|---|
|[FromRoundTwo](../../lean/FromRoundTwo.lean)|9|取子集，邻层投影与升维|
|[Crossing](../../lean/Crossing.lean)|9|删坐标后仍独立，交面交换，七窗总数与反复删项|
|[RankCuts](../../lean/RankCuts.lean)|7|最早交面、低位并集及按第三小值选取|
|[Packing](../../lean/Packing.lean)|9|对照分支的容量、冲突及覆盖推论|
|[Joined](../../lean/Joined.lean)|4|第一套归约，依赖 Join111.Inputs|
|[ThreePairs](../../lean/ThreePairs.lean)|13|三对双层与一层的拼接原则，两方向的蕴含|
|[Slices](../../lean/Slices.lean)|13|真实七圈坐标、二维上界、三维与四维拼接等价式|
|[Weighted](../../lean/Weighted.lean)|7|每方向至少 5 分，按最高逐位支持删项不丢真解|
|[Frames](../../lean/Frames.lean)|8|选取 20、16、12 张图，已固定一张 33 后的余分下限|
|[Lift](../../lean/Lift.lean)|8|四元组须被包含它的每张图允许。候选域逐位计分给出向上放宽|
|[Terminal](../../lean/Terminal.lean)|7|七进制编号单射、按位门槛递推、26 份具体整数表的上界|
|[Sample](../../lean/Sample.lean)|3|直接检查 16 张图的合法性、异向相等、分数、109 个允许位置和 22 对冲突|
|[Seal](../../lean/Seal.lean)|6|用实际 26 份表的机验上界，将可容位置上界 109 及四维上界 110 归约至上述五项前提|

**历史尝试的适用范围。** Weighted111.upper、Frames111.bound 的蕴含式已机验，但其中“不存在任何合格的抽象投影族”或 Frames111.Tests.many 这一前提有[反例](Example.txt)。这两条蕴含不用于最终上界。Seal 只复用了其中有效的选图、必要条件与定义。Lift 的 many 前提限定为至少有 111 个可容位置。Seal 的 multiCover 进一步把数值部分交给实际的 26 张表。

## 两份可单独复算的有限数据

- [TermData.json](TermData.json) 是从初始投影重算后的稳定域转出的 336 个不同整数掩码和 26 组引用。编号为 $343a+49b+7c+d$。在一个位置若有相容的 32 或 33 图，计一张许可。若有相容的 33，再计一张。空位不计。不同位置允许给出相同掩码，不得去掉重复引用。四个方向分别统计，要求各至少五张。
- Terminal111.gate L k 输出至少命中 $k+1$ 个列表元素的位集。sound 证明足额的点不会被漏掉。checked 在内核用 decide +kernel 比较 26 组四方向位集的交与逐项列出的编号集合，并检验每个列表长度至多 109。wordBound 用七进制编号的单射把这个界转到任意四元组集合。验证点数上界不要求列表无重复。[核对脚本](../../checks/verify.py)从数据重新生成两份源码并做字节比对。[转表](makeMasks.py)从物理坐标重算这些掩码，仍属于普通程序。
- Sample111 直接从 [Example.txt](Example.txt) 的 16 行三位数出发，用独立的整数编码检查。每位从 0 到 6，按七进制解释。三个闭合命题均以 decide +kernel 证明。这个样本的数值运算不依赖 Terminal 表。它没有提供一份 109 点独立集。

## 运行记录

公开版本保留 13 个证明模块，另附一个 [C7Bound](../../lean/C7Bound.lean) 汇总入口。采用 Lean 4.36.0 的公开模块导入，mathlib 锁定至 fc4f59e577feb1a4956671bc04ac18aaaf8cd842。见[完整构建记录](../../checks/lake-build.txt)。103 条定理各有一条 `#print axioms`。其中四条无公理依赖，其余仅依赖 propext、Classical.choice、Quot.sound 的子集。显式前提仍在定理类型里，查看公理清单并不能证明这些前提成立。
