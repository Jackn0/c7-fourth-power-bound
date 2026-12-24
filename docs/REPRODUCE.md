# 复算指南 · Reproducing the computation

Read the [report](../REPORT.md) and the [Lean inventory](../computation/verification/LEAN.md) first. All commands below start at the repository root. Pick a new, writable scratch location outside the checkout for the long runs. Keep assertions enabled throughout. The fast checks below are also useful if you cannot run the CUDA searches.

## 1　Lean 入口

```sh
lake exe cache get
lake build
lake env lean lean/C7Bound.lean
```

Lean 4.36.0, mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The lock file pins each dependency. The recorded build started with an empty project build directory and used existing local caches of the pinned dependencies. See [the build transcript](../checks/lake-build.txt). No CUDA or search program runs during `lake build`.

可在仓库根目录新建 `Inspect.lean` 阅读类型，再执行 `lake env lean Inspect.lean`。

```lean
import C7Bound

#print Seal111.Inventory
#check Seal111.asWords
#check Terminal111.checked
#check Terminal111.wordBound
#check Sample111.conflictCount
#print axioms Seal111.asWords
```

Pay attention to the explicit argument `(p : Seal111.Inventory)`. The axiom report does not discharge it. The lemma `Frames111.bound` also takes an earlier, stronger hypothesis for the many-full case. The sample shows why that hypothesis cannot be used. The final argument uses `Lift` and `Seal`.

## 2　Python 标准库即可复查的内容

Use Python 3.11 or newer. No package installation, GPU, SSH or compiler is required.

```sh
python3 -IB computation/verification/example.py
python3 -IB checks/verify.py
python3 -IB checks/verify.py --banks
```

- The first command takes [16 explicitly listed charts](../computation/verification/Example.txt), checks all 96 cross-axis comparisons, and counts 109 admissible positions with 22 conflicting pairs.
- The second checks the 108-word witness, the recorded build and axiom lists, the labelled catalogue totals, the two front-end counts, single-full task intervals and multiple-full logs. It compares raw-coordinate and bit-mask evaluations of all 26 survivors and regenerates the two Lean data files in a temporary directory. It does not launch Lean.
- The third additionally verifies decompressed catalogue hashes and recomputes the support tests on the [1,270,544 initial charts](../computation/verification/banks.bin.xz). Each record is 44 bytes. The first byte encodes axis and slot, followed by a little-endian 343-bit set in 43 bytes. In [RawBanks.log](../computation/verification/RawBanks.log), each `bank` line specifies a six-integer address and the half-open byte range. Repeated elimination takes 761 sweeps. Of 349 cases, 323 fail and 26 remain. The reference output is [checks/audit.txt](../checks/audit.txt).
- On Linux, `sha256sum -c checks/SHA256SUMS` checks file integrity. On macOS the corresponding command is `shasum -a 256 -c checks/SHA256SUMS`. Use a checkout with LF line endings.

这些脚本检查数据传递和部分计算。要核实 349 项之前没有漏解，需要审查或重跑下述穷举。仓库未附带重建成本高的大型中间索引和 GPU 输出，保留了生成程序、逐组记录和校验值。

## 3　从输入重建 · Full replay

The heavy computations use little-endian x86-64 Linux, bash, Python 3.11+, GNU coreutils, tar, gzip, xz, g++ with C++17/C++20 and OpenMP, and NVIDIA CUDA for `one` and `zero`. The original hosts supported AVX-512. CUDA commands target `sm_90` and use `/usr/local/cuda`. The CPU work used a 64 GiB machine for the catalogue and multiple-full cases, and a 256 GiB host with H20 GPUs for the larger cases. These are reference configurations, not established minimum requirements. Use one GPU per run. Expect substantial resource use. Do not pass `-DNDEBUG` or set `PYTHONOPTIMIZE`.

Use a scratch parent with space for the unpacked inputs, indices (the two-face index alone exceeds 4 GB), and outputs. Each first-level output directory must be new. No path in the checkout needs to be writable.

```bash
set -euo pipefail
parent=$(mktemp -d)
work="$parent/replay"
run=computation/verification/rebuild.sh

# Small, self-contained 3D upper bound. No catalogue or GPU.
bash "$run" three "$parent/three"

# Rebuild catalogues' checks, rankings and indices. Run once per fresh host.
bash "$run" inputs "$work"

# CPU-only multiple-full cases and the final 349 addresses.
bash "$run" multi "$work"
bash computation/verification/end.sh "$work"

# Optional additional no-false-negative check of filter bits.
bash "$run" filters "$work"

# GPU stages with CPU tails, run separately.
CUDA_VISIBLE_DEVICES=0 bash "$run" one "$work"
CUDA_VISIBLE_DEVICES=0 bash "$run" zero "$work"

# Optional second CUDA implementation reads back every zero-case record.
CUDA_VISIBLE_DEVICES=0 bash "$run" zero-check "$work"
```

The subdirectory names `round-03`, `round-02` and `gpu1` in the fresh scratch tree maintain relative paths used by the C++ code. All inputs are in this repository. No other checkout is required. Do not launch two stages in the same scratch directory at once. If a stage is interrupted, preserve the diagnostic output and retry in a fresh tree. A timeout or missing file cannot establish infeasibility.

|Stage|Expected result or acceptance condition|
|---|---|
|`three`|194 representatives, 761,608 area pairs, 743,669,080 tests, zero hits|
|`inputs`|101 layer profiles matched, 3,904 rank groups, 3,048 single-axis tasks, catalogue/index hashes checked|
|`multi`|24,940,119 root pairs, empty `Twinned` outputs, 57,181 `Tiered` pairs, 4,266,534 third choices, 349 survivors|
|`end.sh`|26 nonempty domains, with 14 allowing 107 positions and 12 allowing 109|
|`filters`|2,492,306,600 global and 2,487,532,329 restricted probes, no missing bits|
|`one`|649,091 + 1,017,358 + 2,016,542 rows, 0 unresolved. The stride-199 sample is excluded from this sum|
|`zero`|2,122,517,397,015 initial pairs, 473,599,837,840 pass the first gate, 107,314,558 survive the second, 0 unresolved after the CPU tail|
|`zero-check`|3,904 groups matched including all 107,314,558 records|

程序的固定线程数可以在副本中按资源调整。多线程写出的顺序可能变化。单满轴检验按完整的 24 字节记录字典序排序，比较[多重集散列](../computation/k1/logs/SortedOne.log)，保留重复记录。零满轴每组排序后与 [11 份分组清单](../computation/k0/saved/)比对。双满轴和多满轴按地址复核，参见 [multi.py](../computation/verification/multi.py)。末表的排列顺序可能不同，容量和覆盖必须相同。

## 4　哪些步骤实际运行过

- 研究时已完成各分支的全量计算。零满轴的前端另有一份 [CUDA 实现](../computation/mainGPU/redo.cu)，它与第一份共享基础目录和部分主机代码。第二次运行核对每条保留记录。CPU 末段另从全部筛后数据重做。两遍单满轴重放按多重集对上。三满轴以上原分两片，按组号小于 4 和其余分别运行，再在独立工作目录合并验证。
- 公开版直接存放最终生成的单满轴源码和精简的调度入口。`k1/nou/one` 只为抽样对照提供输入。`k1/bare` 实际完成单满轴判定。`k0/replay.sh` 使用纯交面筛选。沿用的部分 C++ 文件把旧入口宏改名为辅助函数，如 `firstpilot`、`obsolete_six`、`oldpeel`，编译器可能对未调用的旧入口报告缺少返回值的警告。
- 发布时重新运行了公开 Lean 工程、上面的 Python 全部检查、独立三维小程序，检查了主要 C++ 翻译单元及生成程序。研究时的大规模 GPU 枚举未为了发布再完整运行一次。新包装脚本的整套串行流程尚待独立复跑。
- [源文件与分支对应表](../computation/verification/LEAN.md)说明了计算与数学之间的责任边界。出现计数差异时，请保留初次不符的组号、命令、提交号及工具版本。
