# 七圈图四次强积的独立数至多为 110

**A computational upper bound for the fourth strong power of the seven-cycle**

Jackn0 · 2026-12-24 · [中文研究报告](REPORT.md) · [Replay guide](docs/REPRODUCE.md) · [Lean 证明范围](computation/verification/LEAN.md)

$$108\leq\alpha(C_7^{\boxtimes4})\leq110,\qquad \alpha(C_7^{\boxtimes5})\leq385.$$

我们给出一个覆盖所有 111 点候选的计算机辅助证明。109 个合法码字是否存在仍然开放。四维的 110 是上界，没有给出 110 点构造。项目尚未经外部独立复核。

**Verification boundary.** The argument combines finite enumeration with kernel-checked Lean lemmas. The final Lean theorem [`Seal111.asWords`](lean/Seal.lean) explicitly takes a five-field `Inventory` hypothesis. The C++/CUDA computations supply evidence for those fields. The kernel checks all 26 final tables, including the upper bound on their sizes. A successful build alone does not establish the unconditional bound. This result concerns two fixed block lengths. It does not lower the asymptotic Shannon capacity bound.

## 三个复核入口

|想核对什么|从仓库根目录运行|需要的环境|
|---|---|---|
|16 张相容投影为何仍不能拼出一份合法码|`python3 -IB computation/verification/example.py`|Python 3.11+ 标准库|
|108 点见证、分支计数、349 组原图、26 份末表与 Lean 常量|`python3 -IB checks/verify.py --banks`|Python 3.11+，无需 GPU|
|全部 Lean 声明和最终定理的前提|`lake build`|Lean 4.36.0 及下列固定依赖|

### 编译 Lean · Build

Install [elan](https://github.com/leanprover/elan). The project pins Lean and all nine package revisions, including [mathlib](https://github.com/leanprover-community/mathlib4/tree/fc4f59e577feb1a4956671bc04ac18aaaf8cd842). Run these commands in a new checkout.

```sh
git clone https://github.com/Jackn0/c7-fourth-power-bound.git
cd c7-fourth-power-bound
lake exe cache get
lake build
lake env lean lean/C7Bound.lean
```

首次使用需联网获取依赖。已有对应版本 mathlib 缓存可省略 `lake exe cache get`。最后一条会打印定理的类型和五项输入。不要在复核前更新锁文件。可对照 [构建日志](checks/lake-build.txt) 和 [无 GPU 复核输出](checks/audit.txt)。

### 读哪几份文件 · Where to start

- [`lean/C7Bound.lean`](lean/C7Bound.lean) imports all proof modules. [`lean/Seal.lean`](lean/Seal.lean) exposes the exact boundary between formal deductions and computation. [`lean/Terminal.lean`](lean/Terminal.lean) proves the numerical bound for the actual tables using `decide +kernel`.
- [`lean/Sample.lean`](lean/Sample.lean) checks a useful obstruction to a simpler proof. Its 16 charts agree on every overlap and permit 109 positions. Those positions contain 22 confusable pairs.
- [`computation/`](computation/) contains the catalogues, C++/CUDA sources, replay scripts, logs and final certificates. The [full replay](docs/REPRODUCE.md) regenerates the large intermediate lists. The small Python checks cannot certify that the front ends enumerated every case.
- [`checks/SHA256SUMS`](checks/SHA256SUMS) covers every tracked file except the manifest itself. On Linux use `sha256sum -c checks/SHA256SUMS`.

## 反馈与使用

欢迎下载、编译、运行和检查本仓库中的代码与数据。若发现疑点，可在 [Issues](https://github.com/Jackn0/c7-fourth-power-bound/issues) 中附上提交号、运行命令、工具版本、分支及第一条不一致的记录。报告中列出了最有价值的审查点。

本项目用 OpenAI Codex 协助完成推导、实现、复算与撰写。此处提供的是独立研究材料，未作平台正式解题提交。
