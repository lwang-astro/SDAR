# Lessons Learned — SDAR Development & Integration

This file records mistakes, gotchas, and pitfalls discovered during SDAR agent sessions
(integrator development, time synchronization, build/baseline methodology).
Each entry documents: what went wrong, why, and how to prevent recurrence.

**Lifecycle**: New entries are added by agents automatically after encountering issues.
Capture rules (grep-dedup before adding, extend in place, category + chronological placement,
Categories maintenance) are owned by `AGENTS.md` → "Lessons-Learned Capture".
Periodically reviewed → verified entries are elevated to `SKILL.md` as hard rules.

---

## Categories

- [Build & Baseline Methodology](#build--baseline-methodology)
- [AR Integrator & Time Synchronization](#ar-integrator--time-synchronization)
- [Hermite Driver](#hermite-driver)
- [Group Switching Criterion](#group-switching-criterion)
- [Documentation & Units](#documentation--units)
- [Python Tools](#python-tools)

---

## Build & Baseline Methodology

### 2026-08-27: Derived preprocessor macros defined in an includer are invisible to included headers

**Mistake**: `AR_G_FUNC_MUL_POT_FAMILY`/`AR_G_FUNC` were defined in `symplectic_integrator.h`, but `information.h`
(included earlier by it) also gates code on them → all family branches silently compiled out, `ds` took the
wrong formula; the only symptom was last-digit float drift in the first output row.

**Root cause**: old macros came from the command line (`-D`), visible everywhere; refactored *derived* macros
inherit include order.

**Prevention rule**: shared derived macros live in their own header (`src/AR/g_func.h`) that every consumer includes
first; when verifying a pure refactor, insert one-shot stderr prints to confirm the expected branch is taken
before trusting bit-level diffs.

### 2026-08-27: Stale binaries in `build/` are not a valid regression baseline

**Mistake**: Phase-0 baselines were taken from existing `sample/AR/build/*` binaries; they differed from
HEAD-rebuilt binaries in 1000/1002 lines (hot fixes were never rebuilt), nearly misattributing a real bug
to binary staleness and hiding the include-order bug above.

**Prevention rule**: for refactors, generate baselines from binaries rebuilt via `git worktree add <tmp> HEAD` —
never trust pre-existing build outputs.

### 2026-08-27: Bit-level output diffs must exclude wall-clock columns

**Mistake**: `SDAR_TIME_MEASURE` prints `Total(s)/Int(s)` (per-step CPU time) which differ every run; they accounted
for 1000/1002 "differences" until physical columns were compared selectively.

**Prevention rule**: normalize/ignore timing/profile columns before declaring divergence (normalize/grep out
`Total(s)`/`Int(s)`-style columns; the SDAR g-func refactor acceptance log in
`SDAR/docs/hierarchical_blogh_impl_notes.md` used this approach).

### 2026-09-13: 自适应步长+混沌系统的步数对比跨构建旗标无效（-O0 vs -O2 差 3 倍）

**Mistake**: 对比 ustabtri `-m full` 步数时，把 debug 构建（-O0 -g，12:56 前的 `~/bin`）产生的日志（S32: 19407 步）与 release 构建（-O2）基线（60542 步）直接对比，得出"步数膨胀 3.8×"的量化结论；orbit 回归也因新旧构建不同被误判为"位级不一致"（实为混沌发散+输出行数不同）。另有两次把墙钟计时列（`Total(s)`/`Int(s)`）差异误当作物理差异。

**Root cause**: 步数受两个放大器控制：(1) 误差控制器阈值（1e-10）附近二值决策——微小的浮点舍入差（-O0/-O2 的 FMA 收缩等）翻转减步决策；(2) 系统混沌（unstable triple 的交换事件）放大一切初始差直到轨迹完全不同。两者叠加使步数对构建旗标、甚至二进制版本极端敏感；orbit 模式输出按步（非按区间）发生，尾部大步跨越多个区间时行数 < 区间数，行数差异又被误读。

**Prevention rule**:
1. 自适应步长+混沌系统的 A/B 对比必须**同一二进制、同一构建旗标**；改代码前先 `git stash` 构建基线二进制留存，改后重建对比（本次 ar.base 流程），不要复用历史日志当基线；
2. `cmp`/diff 判定位级回归时，先剔除计时列（标题行含 `Total(s)`/`Int(s)` 的列号），再比较物理列；
3. 报告此类系统的步数时注明二进制 md5 与构建旗标；能量误差（dE）在同一轨迹内可比，跨轨迹只能比量级；
4. 在混沌系统上验证机制假设（如"-o 影响步数"）必须加**非混沌对照**：ustabtri 上 regular 步随 cadence ±25% 无规律摆动，稳定三体对照显示平坦（±1.6%）——摆动是同步网格扰动引发的轨迹散布，不是机制；机制假设会被混沌散布伪造或掩盖；
5. 改动 ds 恢复/重置逻辑前，先确认它不是历史事故的防护再动手：`integrateToTime` 每次调用入口对工作 ds 的**无条件**向上重置，防的是混沌 dance 中误差长期高于阈值导致塌缩 ds 跨区间滞留（"ds 减小后回不去"）；committed 层的单向 valve 防的是 ustabquin S128 式停滞（24.4M 步 200× 过分辨）。条件重置/对称化这类"优化"会拆掉保险——本次收窄版 C 因此撤销。

### 2026-09-28: 字节级 diff 失败的第一分诊=同二进制复跑（重蹈 09-13 规则 2 + 新增分诊步）

**Mistake**: symplectic_integrator.h 清理后 diff 改动前后的 triple 冒烟日志报 DIFFERS，误以为控制流被改坏；实为计时列（本例第 17/18 列）墙上时间噪声——同二进制两次复跑也互相 DIFFERS，物理列逐位一致。09-13 规则 2 已写"先剔除计时列"，本次未先查教训文件直接 diff，重蹈覆辙。

**Root cause**: SDAR_TIME_MEASURE 默认开启且计时列列号随输出模式变化，肉眼 tail 看不出差异在哪列；教训存在但未进入 diff 前的例行动作。

**Prevention rule**: SDAR 日志 A/B 对比前的例行动作：(1) 同二进制复跑一次，区分"非确定性/计时噪声"与"真实行为改变"；(2) 按列剔除计时列后再 diff 物理列（09-13 规则 2）；(3) 判定"行为是否改变"只以物理列逐位一致为准。

### 2026-10-22: VERSION 的 `e` 后缀靠人工追加是陷阱——先归因脚本再读脚本源码（假 bug 记录）

**Mistake**: 提交前执行 `bash get_version.sh` 后又手工 `echo '469f' > VERSION` 覆盖（正确值 470e），随后把错误值归因为"脚本按十六进制自增了带 e 后缀的版本号"，并据此向用户断言脚本有 bug——脚本实际从不读 VERSION（只做提交计数十进制加法并写出裸数字），错误完全出自覆盖命令本身。诊断未读脚本源码，凭结果反推了不存在的机制。

**Root cause**: 版本号由"脚本产出裸数字 + 人工追加 `e` 实验后缀"两步拼成，人工步骤游离在脚本之外，拼写/进位错误直接写进文件；且当结果异常时，"脚本产出被人工覆盖"这一因果链肉眼不可见，极易归因到自动化环节。

**Prevention rule**:
1. 版本后缀已并入脚本（2026-10-22 起）：`get_version.sh` 写出 `<提交数+1>` 并自动保留既有 `e` 后缀，提交前只需运行脚本+stage，删除人工追加步骤（PeTar `tools/get_version.sh` 同步修复）；
2. 断言"工具 X 有 bug"之前必须先读 X 的源码并复现 X 的原始输出（本次脚本裸输出是正确的 `470`，读三行源码即可证伪）；
3. 检查"自动化输出是否被污染"时先查命令历史里的重定向/echo 覆盖，再怀疑工具本身。

### 2026-10-25: 为某条代码路径构造 A/B 前必须先静态核对路由前提——kickEtot 仅 n≥3 组调用、standalone 组的 acc_pert 需组外邻居

**Mistake**: 为验证 LogH κ-加权记账修复，连造三个 A/B 场景全部空转：整组三体（无外部摄动者，acc_pert≡0）、2 体组+单摄动者与强摄动 2 体组（2 体组走 `integrateTwoOneStep`，根本不调用 `kickEtot`）。第四个场景（3 体组+外摄动者）才激活路径，第五个（T7 移植）才得到定量分离（AR 步数 166k→76）。

**Root cause**: 按物理直觉选 IC，而没有先核对代码路由：`integrateToTime` 里 `n_particle==2 ? integrateTwoOneStep : integrateOneStep→kickEtot`，且 standalone 组的 acc_pert 只来自组外邻居表——场景的必要结构（组员数≥3 + 组外邻居非空）由调用图决定，不由物理直觉决定。

**Prevention rule**: （a）为目标路径列路由前提（组员数、邻居表非空、构建宏），再按前提反推 IC 结构；不满足时用最小激活场景（n=4：3 体组+1 外摄动者）；（b）已有存档验证案例（如 T7）优先移植复用——机制、单位、阈值已被标定，且其 A/B 比值可与历史测量互验（本次 2186× vs TTL 存档 1800×）。

### 2026-10-26: 放宽容量上限前必须审计全部消费者——n_neighbor_max 上限曾隐式守护溢出路径与栈尺寸

**Mistake**: 把 `--hermite-n-neighbor-max`(300) 仅理解为"内存预留上限"。安全审计发现它同时隐式守护两处下游:(1) `checkAndAddNeighborGroup` 无任何容量检查,唯一保护是 `COMM::List::addMember` 内的 `ASSERT(num_<nmax_)`——生产构建(NDEBUG)下静默堆越界写,与 single 路径的显式 abort 不对称(此项为真实潜在 bug);(2) PeTar/SDAR sample `calcAccPert` 用 `n_pert` 尺寸的栈 VLA(`xp[n_pert][3]`/`m[n_pert]`/指针数组,~40B/perturber):10⁵ perturber ≈ 4MB,只有在违反 PeTar 环境要求(未设 `OMP_STACKSIZE`,默认栈 ~8MB,含 noparallel/单线程走主线程栈的路径)且 n_pert ≳2×10⁵ 时才爆栈;按强制要求(`OMP_STACKSIZE=128M`+`ulimit -s unlimited`,需 ~3×10⁶ perturber)不会发生——该项是防御性加固+去除非标准扩展(VLA 是 C++ 编译器扩展),非当下必现 bug。

**Root cause**: 一个"内存上限"参数在代码里同时充当**内存、正确性、栈安全**三种边界;所有下游都默认邻居数 ≤ 上限,但没有任何一处把这个假设写成显式检查。历史上限是 2025-11-17 为 100k 成员 cluster 内存事故打的补丁(commit 6929e5f),补丁只封了内存一侧。

**Prevention rule**: (1) 放宽/移除任何数值上限前,`grep` 该量的全部消费者,逐一回答"超过上限时会怎样"——计数、地址、栈尺寸三类假设都要查,并核对每一假设所依赖的运行环境前提(如栈大小约定);(2) 填充点的容量保证必须显式(增长或检查+报错),不得依赖会被 NDEBUG 剥离的 ASSERT;(3) 依赖输入规模的可变长度数组不用栈 VLA,用 thread_local 按需增长缓冲(稳态零分配、免每次 malloc,`COMM::List::ensureSize` 模式;顺带消除非标准扩展);(4) 给 `COMM::List` 加 `growMem` 这类会搬迁底层数组的 API 前,审计所有 `getDataAddress()` 持有点的存活范围(本次审计:全部读取方为单函数内瞬态,AR 消费与 Hermite 重建严格串行);(5) 设计不变量要注释固化:`NBAdr::adr` 指向 `groups` List 元素与 link 模式 particles 数组,**groups List 自身必须保持一次性预留不可增长**。

### 2026-11-18: BUG note 的代码级假设必须先对实际构建旗标/实测状态核实——gt_drift_inv 在 TTL 与 LogH 构建下是不同规范，hermite 恒 -D AR_TTL

**Mistake**: 排查 `adaptive ds below time resolution` 崩溃时沿 note 的 LogH 读法（`calcGTDriftInv(ekin-etot_ref)`，怀疑 etot_ref 记账被扰动势污染）走了一长段弯路；note 还断言 `--slowdown-ref 1e-30` ⇒ κ≡1。实测两者都错：hermite Makefile 恒定义 `-D AR_TTL -D AR_SLOWDOWN_TREE`，崩溃打印的 `gt_drift_inv` 是 TTL 状态量 `gt_drift_inv_`（=|U|/κ）而非 LogH 族量；且 N=2 组根节点 `pert_out==0` 时 κ=timescale/period（slow_down.h），与 `--slowdown-ref` 完全无关——实际 κ=5.03e13（timescale-max 饱和）。

**Root cause**: 同一符号在不同构建旗标（TTL/LogH、SLOWDOWN_TREE、CM_FRAME、KDK_PERT）下走不同 `#ifdef` 分支、语义不同；CLI 参数→内部状态的推断（ref→κ）没有用日志/print 实测核对就当作事实。诊断入口的 `AR_COLLECT_DS_MODIFY_INFO` 打印（sd、pert_in、n_ptcl）一条就足以推翻两个假设。

**Prevention rule**: 排查任何 gauge/记账类 bug 前：(a) 先看该二进制的 Makefile DEFS 与 `git status`（本次顺带确认未提交 peri-guard 改动默认关闭、无关）；(b) note/注释里的参数→状态推断先用现成诊断打印核实（sd/sd_org/pert_in/pert_out/n_ptcl 都在 Negative_step 行里）；(c) 拿不准哪个 `#ifdef` 分支生效时，用一次性 worktree 加 TEMP-DIAG print 直接观测，不靠静读推断。

### 2026-12-17: 【std::sqrt/std::abs 对 mpfr::mpreal 不编译】MPFR 目标不在常规回归集里——新增的限定调用让 `hermite.mpfrc` 断构建两个多月无人发现

**Mistake**: `hermite.mpfrc` 自 2026-09-28 后再未成功构建：2026-10-03 的 ADJUST_GROUP_DEBUG 插桩（`hermite_integrator.h` geid 块）和 2026-10-13 的退化分支 crossing bound（`block_time_step.h`）写了 `std::sqrt(Float)`，2026-12-17 新增的 `std::abs(Float)`/`std::sqrt` 再添 3 处；mpfrc++ 只在命名空间 `mpfr` 提供带默认舍入模式的 `sqrt`/`abs`（`mpfr::sqrt(const mpreal&, mp_rnd_t = ...)`），限定调用 `std::sqrt` 永远找不到——直到它挡住 `make install`（install 捆绑全部 target）才暴露。旁证：`docs/etot_sd_ref_corruption_fix_notes.md` 当时的记录写成“unqualified sqrt calls”，实际是限定调用，没人复现看错误。

**Root cause**: (1) `Float` 是类型别名（double 或 mpreal），`std::` 数学函数只对内建类型有重载，mpreal 靠 ADL——`std::sqrt/std::abs/std::cos(Float)` 在 double 下合法、在 MPFR 下必炸；(2) 回归矩阵只编译默认 target 与 AR 的 mpfrc 变体，不含 Hermite 的 mpfrc；(3) 文档记录以讹传讹。

**Prevention rule**: ① SDAR 代码里对 Float 一律写**非限定** `sqrt(x)`/`abs(x)`/`cos(x)`（double 下解析到同一个 `::sqrt`，逐位不变；mpreal 下走 ADL）——magnitude 要绝对无歧义时用符号判断 `(x<0?-x:x)`；② 动过 `src/Hermite/` 后把 `make -C sample/Hermite build/hermite.mpfrc` 和 `make -C sample/test build/group_switch_test.mpfrc`（BTLogH+MPFR 的全积分器实例化，已在 `sample/test` 的 `all` 里）纳入回归；③ 文档里写“X 构建失败”时贴第一条错误信息，别凭记忆写原因。

### 2026-12-18: 【诊断和网格没有单次时间预算——S–B / B–B 的单次测试应 ≤ 1 分钟】

**Mistake**: 为定位 abort 又发射了多小时的单次运行：星团 N = 500 跑到 t = 60（2–5 分钟 / 时间单位，单次 1–5 小时）、带 `AR_COLLECT_DS_MODIFY_INFO` 的诊断构建（每个 run 写出 2 GB stderr，单是打印就占去前 10 分钟）；诊断做了近 2 小时才给结论。

**Root cause**: 没有“单次运行 ≤ 1 分钟”的硬上限，run 的时长由 t_end 和输出习惯决定，而不是由要回答的问题决定；诊断信息全量落盘而不是计数；结论没有在“已足以判定假设”的时刻收口（κ_root = 1 对照 + MPFR 对照在半小时内就已给出答案）。

**Prevention rule**: ① 孤立 S–B / B–B 测试一律 `timeout 60`，超时记为“过慢”而不是让它跑完；② 诊断构建的 stderr 走管道计数（awk 分桶），只把末段样本落盘；③ 每个诊断假设先写下“哪种观测能否定它”，拿到否定性观测后立即收口汇报，补充实验放到用户确认方向之后；④ 星团级验证用短窗口：从一个公共快照重启、只比 Δt ≤ 0.5 的窗口（≤ 1 分钟），不再整程跑到 t = 60。

### 2026-12-18: 【SDAR 公共头文件的改动必须过 PeTar 编译检查——`particles[i].pos` 在 PeTar 里是 `F64vec`，不是 `Float[3]`】

**Mistake**: 控制器舍入地板先用 SDAR 自己的三套构建（double、MPFR、AR driver）验证通过，差一点就报告“完成”；补做的 PeTar 编译检查（只编译不安装，31 s）在 `calcEnergyRoundoffFloor` 处报 `cannot convert ParticleSimulator::F64vec to const Float*`。

**Root cause**: SDAR 的 `Particle::pos` 是 `Float[3]`，PeTar 的硬粒子包的是 FDPS 粒子（`pos` 是 `ParticleSimulator::F64vec`）；头文件里的模板代码只对着 SDAR 的粒子类型写，`const Float* xi = particles[i].pos;` 在 SDAR 里合法、在 PeTar 里必炸——同一个模板类的三套实例化只有 PeTar 的那一套没被编过。

**Prevention rule**: ① SDAR 公共头文件里对粒子坐标一律下标访问（`particles[i].pos[c]`）；② `SDAR/src/` 有改动就在报告前做一次 PeTar 的只编译构建（`make -C PeTar -j16`，不 install、不 select），double、MPFR、PeTar 是同一个头文件的三个编译目标，缺一不可；③ `sample/test/Makefile` 的目标只依赖 `.cxx`、不依赖头文件——只改头文件后 `make` 报 up to date 而不重编（本次单元测试二进制比头文件旧，到 review 才发现），重编用 `make -B`，报告前核对每个验证二进制的 mtime 晚于头文件。

**复发 2026-12-25**：`calcFarPertTideRatio`（成组侧扰动门的扫描，item 12 首次尝试）把坐标写成
`const Float*`、id 写成 `int`（PeTar 的 `id` 是 `S64`）；SDAR 单测 137/137 通过后直接发射了
一小时的验证战役，PeTar 只编译排在战役最后一步才报错。④ PeTar 只编译是**任何战役/委派
之前的闸门**（委派指令里放第 0 步；控制器顺序固定为：单测 → PeTar 编译 → 战役），不是收尾
项；⑤ 同一条规则覆盖 `id` 与任何粒子字段——公共头文件里新增的函数签名不要窄化 SDAR 粒子
字段的类型。

### 2026-12-18: 【A/B 对比运行必须单线程且不超订——超订下未改动的参考二进制从 abort 变成跑完】

**Mistake**: 38 个进程 × 32 个 OMP 线程并发跑验证集时，未修改的参考二进制在 T7 上跑完了（不超订时 6 次里 6 次在 t = 0.0234 abort）、在 S6_s1 上到 t = 0.05 才 abort（正常 6.1e-5）；差一点把这组参考结果当成真值写进对比表。

**Root cause**: 未查（OMP 调度相关的浮点归约顺序是候选）；同类现象见 2026-11-03 条（PeTar BSE kick 在 OMP 下逐 run 不可复现）。旁证：单线程下重复运行的物理列逐位一致，只有 `[s]` 墙钟列不同。

**Prevention rule**: ① 对比运行固定 `OMP_NUM_THREADS=1`，并发数 ≤ 核数；② 参考与新版各重复一次、核对物理列逐位一致后再下结论；③ out.log 的 md5 / diff 先去掉带 `[s]` 的列（2026-08-27 条的同类）。

### 2026-12-21: 【`ADJUST_GROUP_DEBUG` 构建与生产旗标构建数值不等价——验证跑必须用生产旗标集】`geidCalcEtotTrue()` 在每次成组变化时回写组员坐标

**Mistake**: 清理判据代码后做回归，调试旗标集（`AR_DEBUG`/`BINARY_DEBUG`/`HERMITE_DEBUG`/`ADJUST_GROUP_DEBUG`）的构建与清理前逐位相同，而生产旗标集的构建与它从第一个块步起就不同（seed-6 窗口 24402 个单元不同）；此前 7 个 seed 的 m0/m1 对比、归因和耗时全部用的是带该宏的 "quiet" 构建（`sample/Hermite/Makefile` 的默认 `CXXFLAGS` 也带它），即那些数字不是生产构建的轨迹。

**Root cause**: `ADJUST_GROUP_DEBUG` 不是纯打印：`adjustGroups` 在每次成组事件调用 `geidCalcEtotTrue()`（真 N 体能量，O(N²)），它先执行 `writeBackGroupMembers()`——把组员坐标从组坐标系回写进 `particles[]`（带末位舍入），于是每次成组变化都多了一次状态改写（静态核对：宏内其余语句只动 `geid_*` 自己的存储或打印用的局部量；"回写即全部原因"未做单独实验，宏 ± 对比是实测）；其余三个调试宏单独加入时与生产构建逐位相同（已实测）。对已提交的 HEAD 构建（不带群的切换）做同样的 ±宏对比，结果同样不同——与本次清理无关，是既有行为。

**Prevention rule**: ① 任何要报数值的运行（A/B、回归、标定、耗时）用生产旗标集构建；调试宏只用于小系统的定位打印，且用前先在同一窗口做"±宏"逐位对比（单线程、去 `[s]` 列），确认数值惰性后才可混用；② 调试代码不得调用改状态的函数：在副本上算（`geidCalcEtotTrue` 应回写前备份、算完恢复，或改成对临时拷贝求和）；③ `sample/Hermite/Makefile` 的默认 `CXXFLAGS` 带全套调试宏——`make install` 装出的 `~/bin/hermite.*` 是调试构建，不能当生产参考；④ 两个构建逐位不同的归因顺序：先逐个宏单独加（4 次短跑），再在宏内找非打印语句（本次 16 个块里只有 `geidCalcEtotTrue` 调 `writeBackGroupMembers`）。

---

### 2026-12-22: out.log 逐位比较必须按列名剔除 `prof_*[s]` 计时**字段**——"剔除含 [s] 的行"只删掉了表头

**Mistake**: 判据重构的 A/B 锚点验证用"逐行原文 diff"比较两个 `out.log`,得到"5/6 行不同、物理列分叉"的结论,据此认定逐节点重构与结构体删除改变了分组决策;随后一轮错误方向的归因——假设检验型重编译(子树质量和 vs 节点 m1/m2)、从会话记录逆向重建 v22 源码、给闸门函数加打印追踪 5.5M 次调用——全部"证实"分歧存在,直到把首个不一致字段对到表头列名才发现:**第 74 列就是 `prof_tot[s]`,差异全部来自 8 个 wall-clock 计时字段**(prof_tot/prof_H4_single/prof_H4_group/prof_adjust/prof_init/prof_modify/prof_select/prof_AR),物理列逐位一致、全部锚点通过。

**Root cause**: hermite 驱动的 `out.log` 把计时作为**字段**嵌在每个数据行的全局段末尾(表头 74–81 列),不是独立行;旧经验"对比须剔除 [s] 计时列"被误执行为 `grep -v "\[s\]"`——只有表头行含 `[s]` 字样,数据行里的计时值一个都没剔除。且"物理分歧"结论在未做列名对齐的字段级核对前就下了,假设检验重编译在计时噪声下必然"失败",反过来强化了误判。

**Prevention rule**: ① `out.log` 逐位比较必须解析表头行、按列名剔除所有含 `[s]` 的**列**(每行 split 后按列索引删),剔除行是无效操作;② 报"物理分歧"前先做一次字段级对比并打印首个不一致字段的**列名**——本条规则一步即可暴露 prof_tot[s],省去整轮假归因;③ 两个不同二进制的计时字段天然不同,任何"重编译对照实验"在未剔计时列前都不能作为语义分歧的证据。(同类早期条目:2026-08-27"墙钟列"、2026-09-28"字节级 diff 三分诊"——本条新增两点:计时以**字段**形式嵌在每个数据行内;报分歧前先按列名做字段级对齐。)

---

### 2026-12-23: 成本归因必须先量参照组的耗时——种子 5 的"成本墙"是模式 1 的固有性质,被误归因给规则改动

**Mistake**: 统一根规则的无条件版在 7 种子并行跑完后,种子 5 耗时 820 s、其他 6–26 s;未核对旧规则在同一种子上的耗时,即下结论"规则改动导致 30–40× 代价爆炸、κ 的真实功能是成本守卫",并据此设计了守卫版方案、写进计划与汇报。核对原始扫描记录(run 目录 `done` 与 `input.dat` 的 mtime 差)后发现:已提交的旧规则在种子 5 上同样要 748 s,模式 0 也要 341 s——种子 5 在模式 1 下本来就慢(机制见下一条:被拆开的紧密四体系统的质心步长决定了全局步进节奏),与根规则无关。

**Root cause**: 扫描汇总表(summary.md)没有耗时列,旧运行的耗时无法就地查到;"其他种子都很快"被当成"该种子以前也快"的证据;A/B 对比只配对了精度与转换数,成本维度没有配对。

**Prevention rule**: ① 任何"改动导致代价变化"的结论,必须有同条件下参照组的实测耗时(扫描 run 目录的 `done`/`input.dat` mtime 差即可回溯);② 扫描/基准汇总表固定带耗时列;③ 单个种子的异常先查它在基线里的表现,再谈归因。

---

### 2026-12-23: 耗时归因必须落到"每个群"——聚合计数器给出的两个机制都是错的,代价承担者是与触发系统无关的另一个群

**Mistake**: 定位到种子 5 在模式 1 下唯一的决策差异(四体系统 (474,381)+(376,201) 被闸门否决、保持为两个独立双星群)之后,没有做逐群测量,就先后两次把约 750 s 的耗时(模式 0 为 341 s)归因给:(1) "被否决的候选对在每个块步被重新评估、质心被钉在最细块上";(2) "这对双星自身的 AR 代价"。逐群插桩(落点数、每群 AR 步数、谁决定步进时刻、落点内每个 AR 步的实际时长)后两者都被否定:`checkNewGroup` 所在的 `prof_adjust` 只有 0.32 s / 651 s;那两个双星群各占 AR 步数的 0.8%(每次落点 26 步);78.5% 的 AR 步数落在 0.8 之外、与触发系统毫无关系的四体群 (16,197)+(405,334) 上(4.89e7,模式 0 为 5.9e6)。

**Root cause**: 总体计数器(`H4_step_group`、`AR_step`、`prof_*`)只回答"多少",不回答"谁、为什么";从"哪个系统的决策不同"直接跳到"它的代价在哪",跳过了中间两环——(a) 谁决定步进时刻(质心步长最小的粒子或群决定全局步),(b) `integrateGroupsOneStep` 在每个步进时刻把**所有** AR 群重新落点,所以节拍决定者的小步长由所有群分摊。插桩本身还踩了两个坑:`time_next_` 在 `time_` 时间系(不是 `getTime()` 的绝对时间),跨段时间原点平移后差值变负、直方图出现假桶;`-t` 没超过第一个输出时刻时统计根本不打印。

**Prevention rule**: ① 耗时或步数归因必须附逐群表(落点数、AR 步数、每次落点步数)和"步进时刻归属"表(谁的 `time_next_` 最小),只凭聚合计数器不下机制结论;② 触发系统不等于代价承担者:先量逐群,再谈机制;③ 机制命名之后再做一个干预实验(只改被指认的那一环,看代价是否消失)——"量级吻合"不等于"实验证实";实验本身要先证明改到了:输出与生产版逐位相同就说明改动路径没有被执行(本例第一次"否定"即由此而来——always-resolve 使 `calcOneGroupCMAccJerkNB` 成为死代码,真正生效的是 `calcOneGroupMemberAccJerkNB`),有效的实验是第一个输出间隔群质心步数 41640 → 3499;④ 插桩取时间差一律用同一时间系(`time_next_[i] - time_`),并确认 `-t` 大于首个输出时刻;⑤ 汇总表只从**已完成**的 run 生成:引用数字前先确认该 run 的 `done`/rc 存在——本例第二次犯同类错误(种子 5 还在跑时引用了它第一输出行的 121 s/68 transitions,完整运行是 727 s/168,计划里的中位数、转换总数、耗时结论全错,审查者重解析后才修正),并行批次要等 `wait` 返回再写记录。(实测链见 `docs/h4-group-switch-criterion_notes.md` §3；原始记录在已退役 plan 的 git 历史 §3.5 *Seed 5 diagnosed*。)

---

### 2026-12-26: 【TimeMeasure 的 start/end 不配对让 prof 列打出≈开机时长的负值——加计时器必须审计 start 与 end 之间的每条返回路径】平衡断言已兜底

**Mistake**: 条件展开的孤立运行里 `prof_tot[s]` 列打出 −4.1e7 量级（≈该机器开机秒数 ~450 天），同用例的单极版正常（0.005 s）；受影响战役的耗时只能退回墙钟测量。修复后 A/B 验证：6/6 隔离用例非计时列逐位不变，症状用例（t3 6.5e-5）的 prof_tot 从 −4.10e7 恢复为 0.0082 s。

**Root cause**: `COMM::TimeMeasure` 以 `start(){time-=wtime()}` / `end(){time+=wtime()}` 累计——多调一次没有配对 `end()` 的 `start()`，就把整个单调时钟读数（开机时长）减进累计值。本次共两处失衡：Hermite `integrateGroupsOneStep` 的 `n_group_tot==0` 提前返回（start 在函数头、end 在函数尾），AR `integrateToTime` 的两个 interrupt 提前返回。开局无群的运行（宽初始间距 + 不成组的设计代次：旧判据、方案 1 门）每次组步进调用都踩中第一条路径、中断事件再踩第二条；单极设计 t=0 无条件成组、从不踩中——所以伪影与"设计代次"相关，而非二进制新旧相关，且运行时长越短（远小于开机时长）伪影越显眼。

**Prevention rule**: ① 给代码加 TimeMeasure 插桩时，逐条审计 `start()` 与 `end()` 之间的**每个 return**——多返回路径用双 end 模式（`initialIntegration` 的两条 return 各自配对是对的，`integrateGroupsOneStep` 是反例）；② "prof 列出现开机时长量级的值"就是未配对指纹：负值=多 start，正值=漏 start；物理列不受影响，但计时列污染一切成本对比（计时列的剔除对比方法见 2026-12-22 条）；③ TimeMeasure 现带平衡断言（未配对当场 abort，NDEBUG 下消失）；注意 `AR::Profile::writeBinary` 是 `fwrite(this)` 整体转储、`TimeMeasure` 加成员会改快照布局——该转储 API 目前无调用者（2026-12-26 核实），若将来启用需一并核对。

---

### 2026-12-29: 输出表的 `dE`/`dE_SD` 列是绝对能量差——当相对误差用会错标定，一律从 `Etot` 列重算

**Mistake**: step-D 孤立探针分析把打印列 `dE`、`dE_SD` 直接当相对误差曲线；它们是绝对能量差（`Etot − Etot_ref`）。本次被一致性检验拦下（重算列与打印列对照），未产生错误结论。

**Root cause**: 列名 `dE` 语义是"能量差"而非"相对误差"；跨运行比较速率时（孤立用例 vs 星团的 |Etot| 标度不同），绝对/相对混用会错位。

**Prevention rule**: 误差曲线一律从 `Etot`（及 `Etot_SD`）列重算 |Etot(row) − Etot(0)|/|Etot(0)|；打印的 `dE*` 列只作交叉验证（应等于未归一的差）。

---

### 2026-12-29: 归因结论必须标注适用域——从孤立单元外推到星团的“截断伪装”推断被直接测试否定

**Mistake**: eta_4th 孤立阶梯证明孤立 q4 单元漂移 ∝ eta⁴ 后，我在 plan 收口段把该标度外推到星团（“星团每次着陆注入 ~5e-11 是质心步截断的伪装”）。同日的星团长窗 eta 双臂直接否定：星团带 eta 平坦（s2 3.3e-5→3.6e-5、s7 1.4e-5→2.6e-5）——孤立律不迁移。

**Root cause**: 孤立单元回答的是“该单元的机制”；星团带是多机制混合（着陆/转换/changeover 级的 eta 无关通道），在星团上没有直接 eta 测试前，外推只是推断——我却把它写成了结论。

**Prevention rule**: 跨系统的机制结论必须标注适用域（“孤立单元”/“星团”），且在被断言的系统上直接验证前只能写成推断；收口文档里“X 是 Y 的伪装”式的等价断言必须随后续实验复核。

---

### 2026-12-30: 【边界/分辨率网格的探针必须先确认能移动决策；整系统能量误差有底，定量结论用子系统指标复核】

**Mistake**: item-1 的 slope 跨验证第一版探针（s2/s7 × raw 3e-7…3e-6 @ ds-scale 0.5）无判别力——三格转换数完全相同（627/632）：s2/s7 是 eta 无关游走主导的种子（对边界不敏感），有效边界 raw/16 落在种群判别区间之下；且我在战役简报里把边界族方向写反（"谷值/16"）。第二版用整系统能量误差得出"最优有效边界 ds 不变"，被作者指出：整系统指标有底（standalone ~1.5e-7；PeTar 单精度树 + 树近似 ~1e-6），承载结论的两格（s3 1.45e-7 / 2.39e-7）都贴底——相等只说明饱和。子系统指标（E_sub，底 ~1e-8）复核后才成立。

**Root cause**: ① 探针设计没有先核对"被测参数的变动会不会改变决策"（转换数/成员表）；② 种子选择沿用了归因战役的"eta 平坦"种子而非"边界敏感"的 s3/s6；③ 整系统能量误差混合了 500 体的 Hermite 底噪，对具体 3/4 体事件的表示误差（1e-8…1e-5）分辨不足。

**Prevention rule**: ① 网格战役前先做"决策敏感性"预检：相邻格的转换数/成员表必须不同，否则探针无判别力；② 判边界/分辨率效应用对边界敏感的种子（先看锚点网格里谁的误差随参数动）；③ 整系统能量误差只作定性——定量结论（ds 不变性、谷位置）用子系统指标（层级内部能量 E_sub）复核；PeTar 侧尤其如此（树底 ~1e-6 使整系统指标对这些效应盲）。

### 2026-12-30: 【读 standalone out.log 快照与群成员的坑——汇总列宽不固定、成员态在快照里、群结构只在 checkpoint】

**Mistake**: 子系统分析首版解析错位：按固定列偏移读 out.log 汇总区，但 SD 列数（SD_factor 三元组）随运行变化，偏移必须从表头名定位；想从快照行读群树/成员关系，但快照只列成员态与 c.m.，没有群树块。

**Root cause**: 输出格式没写明可变列；快照区（状态）与 checkpoint（结构）的职责分工不在读取路径上。

**Prevention rule**: ① 解析 out.log 一律按表头名定位，以 `N` 列作为快照区起点；② 群成员关系从 `input.dat.last`（magic 0x48434b50，H4Particle 184 字节）读，或用成员态重算 R_min 谓词——注意对偏心系统谓词结果不等于群状态（距离规则 chatter）；③ 快照里的成员态可逐行算内轨道根数与 E_sub。

### 2026-12-30: 【启动器的 shell 分词吞掉被测选项的值——运行静默退回默认，输出与对照逐位相同；启动后先核对 `input.dat.par`】

**Mistake**: 子代理用启动器拼 hermite 命令时，未加引号的展开在分词中丢掉了 `--ecc-auto-step 8` 的参数，该臂实际以默认值（关闭）运行，结果与关闭臂逐位相同——与“选项无效果”无法区分。

**Root cause**: 命令串里的 `$VAR` 未加引号，且没有核验选项是否到达二进制；“与对照逐位相同”本是异常信号，却被当成结果。

**Prevention rule**: ① 启动器里的展开一律加引号（`"$VAR"`、数组 `"${arr[@]}"`），或用 bash 数组拼命令；② 启动后逐 run 核对 `input.dat.par` 里被测选项的回显值（本次正因这一步抓回）；③ 任何“与对照逐位相同”的臂，先复查 `.par`，再解读。

## AR Integrator & Time Synchronization

### 2026-09-13: -m full 断言 `_ds>0` 根因是 live/backup H 评估器公式不一致，而非时间同步逻辑

**Mistake**: unstable triple 在 BTLogH+TTL 构建下 `-m orbit` 正常、切换 `-m full`（时间同步）后 `ASSERT(_ds>0)` 崩溃（`integrateOneStep` 收到 ds=0）。初步推断指向时间同步的 ds 缩放分支或负时间步分支（gt_drift_inv_ 变负）——gdb 条件断点 `dt<0` 证明负时间步分支**从未执行**，推断错误。真实机制：`integrateToTime` 的逐步误差检查 `|H - H_bk|` 中，live 端 `getHSlowDown()` 用 `calcH`（LogH 形式 log(pt)−log(−U)，误差除以 |U|~9e2），backup 端 `getHSlowDownFromBackup()` 在 `#ifdef AR_TTL` 分支遗留旧 TTL 形式 `(E−Eref)/gt_kick_inv`（误差除以 gt~2.4e5）。同一状态两公式相差 ~265 倍尺度，`|H−H_bk|` 含一个 **ds 减小永远无法消除的常数偏移**；当累积能量误差恰好使偏移压在 `energy_error_relative_max` 阈值之上时，能量误差分支每 2 次迭代无下限地减半 ds，~1074 次后 ds 下溢为精确 0 → 断言。`-m orbit` 不触发仅因该检查只存在于 `integrateToTime`。

**Root cause**: live 端 H 评估器曾整体切换为 `calcH`（TTL 形式全部被注释），但 backup 端两个孪生函数的 `#ifdef AR_TTL` 旧分支未同步删除——部分重构遗留。诊断被误导的原因：症状（仅 -m full 崩溃、崩溃前 ds 被 cost valve 抬升 11.5 倍、gt_drift 塌缩）都指向时间同步/valve，但那些只是把能量误差推到阈值边缘的背景条件，不是崩溃机制本身。

**Prevention rule**:
1. 改任何"成对评估器"（live / FromBackup、当前值 / 备份值）一侧的公式时，必须 grep 孪生实现并同步修改，二者用同一表达式；
2. 诊断"自适应步长死亡螺旋"类崩溃（ds 反复减半→下溢）时，先用 gdb 在修改点打印轨迹（每次 ds 修改输出 t/ds/H/H_bk/gt），确认误差信号是否随 ds 减小而下降——不下降即为常数偏移（公式不一致或状态函数混入非状态量），不要先怀疑步长调整逻辑本身；
3. gdb 条件断点是廉价证伪工具：先对初步假设设条件断点（如 `dt<0`），未命中即可排除，避免在错误分支上深挖。

### 2026-09-13: integrateToTime 着陆分支隐含"sorted cck ∈ (0,1]"假设；Yoshida-B(-8) 违反且会计口径随改动漂移

**Mistake**: 给 `integrateToTime` 加预测式截断时，用 `getSortCumSumCK(cd_pair_size-1)` 当作"ΣCK=1"使用——对正阶与 -6 恰好成立（偏和最大值=1），但 Yoshida 第二法（负系数，如 `-k -8`）的 sorted 表末项是最大**偏和** 1.406 而非总和，dt_pred 高估 40%。同轮 review 还发现：着陆分支 `ds[ds_switch] *= cck_prev` 在 -8 下直接产生负 ds（cck[0]=−0.406）——`-m full`+`-8` 在基线就崩（`ASSERT(_ds>0)`），属预存在缺陷。另两处自查教训：(1) ds 地板首版以 `ds_init`(=info.ds) 为基准，而估计器在密近相遇会给垃圾值（实测 2.6e11），健康步长被误报"下溢"——地板必须自洽（时间分辨率 `time_error*gt` 口径）；(2) CLI 校验首版用 `cck<=1.0`，把浮点累加出 `1+1ulp` 的正阶 +8 误拒——致命条件只是 cck≤0，边界比较必须给舍入留缝。

**Root cause**: 辛系数表有两种语义（时序偏和 vs 总和；比率乘子 vs 归一化权重），代码消费方各自隐含假设且无文档；`n_step_tsyn` 的语义还会随"完美着陆不进入 tsyn 计数分支"而改变（跨版本只能比总步数，不能比 tsyn 步数）。

**Prevention rule**:
1. 凡改 `integrateToTime` 的着陆/截断逻辑，必须用 `-k -8` 冒烟（暴露 cck 假设违规）+ `-k 8` 冒烟（暴露边界 ulp 问题）+ 两体输入（`integrateTwoOneStep` 路径无其他覆盖）；
2. ΣCK 按构造恒为 1（已核对生成器全部分支：正阶递归权重和为 1，-6/-8 硬编码表和为 1，偏差 ≤2e-15 纯舍入），代码直接用常数 1.0 即可；禁止把 sorted 表末项当总和（负系数阶末项 = 最大**偏和** ≠ 1，-8 实测 1.406）；
3. 自适应循环的防御地板锚定在**浮点推进下限**（单步 dt < ~4 ulp·max(|t_end|,1)，与 time_error clamp 第二项同口径），不锚定在可能为垃圾的估计器输出（ds_init/info.ds），也**不能**用 time_error 当地板（见下一条 ustabquin 误杀）；
4. 报告/论文引用 `n_step_tsyn` 时注明二进制版本——着陆算法改动会改变其会计口径。

### 2026-09-13: ds 地板用 time_error 口径误杀健康着陆的最后一步（ustabquin dance）

**Mistake**: ds 防御地板第二版用"单步 dt < time_error 即无法收敛"作 abort 条件。ustabquin `-m full` 在 dance 相（t=0.1006，gt_drift_inv~4e7）崩溃：gdb 轨迹显示 dt_end=2.5424e-14 仅比 time_error=2.5e-14 **大 1.7%**，landing 几何收敛（每步 ×0.098）从 ds=4.17e-6 直接跳到 4.07e-7、跳过目标 ds*≈1.06e-6——而那一步 dt=9.8e-15 < dt_end 属**欠冲**，time_ 推进后剩余 1.56e-14 < time_error，正好落入 finish window 完成着陆。地板把这条完全正常的收尾路径拦下 abort。同旗标 debug 基线对照确认基线在该点毫无困难。

**Root cause**: "dt < time_error ⇒ 窗口无法闭合"推理错误——finish window 判定是 time_ 落入 [end−err, end+err]，dt_end 略大于 time_error 时一步欠冲即可进窗；landing 收敛序列的几何步进（×0.1）远粗于 time_error 尺度，"跳过目标后欠冲进窗"是常态而非病态。真正的不可收敛只有浮点级：dt 小于 ulp(time) 时 time_ 不再推进。

**Prevention rule**:
1. 防御性 abort 的阈值必须取"物理上确实无法继续"的下限（浮点推进下限），不能取"看起来太慢"的工作阈值——后者会把合法收敛路径误判为卡死；
2. 新增 abort 守卫后，除常规回归外必须跑一个"极端 gt + 着陆"场景（ustabquin dance 即是最小复现：gt~4e7、dt_end/time_error≈1.02）；
3. 诊断此类误杀：gdb 在守卫处打印 dt_end 精确值与 time_error 比较——dt_end 仅比阈值大百分之几时，几乎必然是阈值设计错误而非系统卡死。

---

### 2026-09-14: quad_sd2 slowdown B--B 的 Δa/a 漂移回归——LogH sum gauge 误乘 κ（85bb681）+ tsyn 截断放大（d86b1e2）；当日误诊两次

**Mistake**: 诊断链上连续犯两个错。(1) 第一轮：把 `Large_energy_error` 初始化爆发（全部消息 t<4.2e-4）+ 慢盘 I/O 节流误判为"运行卡死"，且用 **1e-3 量级的粗精度**比较各版本 a1/a0（打印 4 位有效数字），在 9 月各版本"彼此一致(≤3e-3)"后就宣布"物理健康、无回归"——**基线选错**：正确基线是参照数据的生产二进制（Aug 1-3, `hermite_old`/e55ff89），其 Δa/a 长期 ~4e-8，比 3e-3 小四个量级。(2) 第二轮全精度对比才确认真实回归：85bb681（08-29）给 LogH sum gauge 的椭圆有效周期**乘了 slowdown 因子 κ**（新 `calcLogHSumGaugeIter` 替换从不乘 κ 的 `calcDsKeplerBinaryTree`），ds 放大 κ 倍（quad_sd2 binary1 κ≈19、binary2 κ≈509）→ 每区间能量误差贴着 -e 检查阈值 → binary1 Δa/a 线性漂移（6.4e-6/t，t=4153 外推 2.7e-2）；d86b1e2 首步预测截断在此基础上再降 37% AR 步数 → 6 阶误差 ×16 → 漂移 9.5e-5/t（15×）。用户指出"老版 Δa/a<1e-7、新版>1e-3"后定位完成。

**Root cause**: (a) 85bb681 的验证集（ustabquin 等）全部无 slowdown（κ=1），P·κ 与 P 相同 → 回归只在 κ≫1 的 Hermite slowdown 组路径暴露；(b) 诊断时"同类版本互比"代替"参照基线比对"，且比较精度（4 位）掩盖了 1e-7 vs 1e-3 的四个量级差异；(c) 消息条数/推进速度是运行学症状，精度结论必须来自 .log 的轨道量全精度重算。

**Prevention rule**:
1. 精度回归判断必须满足两个条件：(i) 基线 = 参照数据的生产二进制（git worktree 重建或 `~/bin/hermite_old` 类存档），(ii) 比较用全浮点精度（%.2e）的轨道量（Δa/a、dE），禁止 4 位打印的"看起来一致"；
2. 改动 ds 估计器的任何公式，验证矩阵必须包含 **slowdown κ≫1 用例**（Hermite 组路径）而不只是无 slowdown 的 AR -m 路径；κ=1 时新旧公式逐位相同不代表 κ>1 时安全；
3. 2026-09-14 修复：`calcLogHSumGaugeIter` 椭圆层去掉 κ 乘子（恢复 08-29 前 LogH 语义；κ=1 逐位不变，ustabtri/quin/quad 论文数字不受影响；BTLogH 路径的 P·κ 是 Aug 论文数据既有基线，保持不动）。修复后 quad_sd2 h4：0 消息、Δa/a≤8.5e-8 至 t=600、比 AUG 省 26% AR 步（tsyn 截断收益保留）；κ=56000 的 sd1e2 配置 60 秒到 t=1024 正常；
4. "卡死"判定先分离 I/O（tmpfs 复跑）再看消息时间直方图（见同日 I/O 节流误判）——但 I/O 结论不能引申为精度结论，两者独立验证。

---

### 2026-09-14: BTLogH 乘积 g 在 2 粒子组（pair 路径）发散——验证矩阵系统性盲区

**Mistake**: BTLogH → Hermite/PeTar 迁移接线完成后做 gf1 冒烟，`--g-func 1` 在**所有含 2 粒子组的场景**立即发散：AR standalone 孤立双星 dE→1.4e15 且输出失控（26GB）；H4 孤立双星（κ=64000）、quad_sd2 双 2 粒子组（κ=21.8）、ustabtri 内双星组（**κ=1**）均 NaN abort。历史 BTLogH 验证矩阵（ustabtri/ustabquin/quad B--B--S、Scheme G 回归 R1-R7）**全部是 3+ 粒子单组**，走树路径（`integrateOneStep` 树版本）；2 粒子走独立的 pair 重载（`integrateOneStep` 2 体版本，KDK/non-KDK 两分支），其乘积形式分支从未被任何验证覆盖。"2 粒子时 BTLogH 的 g ≡ 单对势（=LogH）"的代数论断让人误以为无需专门验证——实际上 pair 路径的 drift 因子积分（`dgt_drift_inv *= gt_kick_inv_`，乘入**含 κ** 的 gt_kick_inv_=U/κ）与 gtgrad（乘积分支给**不含 κ** 的 ∇ln U）口径不一致，`gt_drift_inv_` 偏离 g_kick 量级并失控（dump 实测 2.5e-11/3.95e10 vs g_kick O(0.1)）；κ=1 亦失败，κ 大则恶化更快。

**Root cause**: (a) 组粒子数决定代码路径（2=pair 重载 / 3+=树路径），验证矩阵按"系统拓扑"（三体/四体/五体）设计而未按"代码路径"覆盖——全部多体测试恰好都绕开了 pair 重载的 g_func 分支；(b) 代数等价（g_product=U/κ=g_sum）只保证 g 值相同，不保证 kick/drift 分解与 gt 演变的数值实现一致；(c) H4/PeTar 中 2 粒子组恰是最常见组型（孤立双星），盲区落在生产最重的路径上。具体两缺陷：① `applyStableCheckAndSlowDown` factor=1 分支不同步 `sd_root.period`（2 粒子根=叶子永不进 `calcBinaryTreeSlowDown` 内循环）→ BLogH ds 估计器读到构造默认 DBL_MAX → ds=inf（LogH 口径在线算 P 从不读该成员故隐形）；② pair 路径 `dgt_drift_inv *= gt_kick_inv_` 平白多乘 U——pair 路径直接消费 interaction 层原始 ∇U gtgrad（÷U 的 ∇ln U 换算只在树路径包装层做），**圆轨道 v·∇U≡0 使该缺陷在两体圆轨道测试中完全不可见**。

**Prevention rule**:
1. g-func（或任何按宏分支的算法路径）的验证矩阵必须按**代码路径**而非系统拓扑设计：至少各包含一个 2 粒子（pair 重载）与 3+ 粒子（树路径）用例 × {κ=1, κ≫1} × {圆轨道, 偏心轨道}；"代数上等价"不能替代运行验证；
2. **数学上两模式恒等的路径不应有任何模式分支**：两体时乘积 g ≡ LogH 求和，`integrateTwoOneStep` 中的 `AR_G_FUNC` 分支本身即错误（最终修复=整段删除）。曾以 `*=κ⁻¹` 试图"对齐口径"——κ=1 时恰为无操作故通过两体验证，κ=21.8 仍失败；等价性应通过删除分支达成，而非补系数；
3. 圆轨道是危险的验证用例：v·∇U≡0 使 drift 梯度类缺陷完全静默；两体最小验证必须含偏心轨道（e=0.9 即可在数步内暴露）；
4. H4 场景的 gf1 冒烟最小集：孤立双星（`bin2.dat` 型输入）+ 一个含 2 粒子组的少体系统（quad_sd2 拆组型）；AR standalone 孤立双星是最小复现载体（`ar.btlogh.ttl.sd.cm --g-func 1 -t 1 <2粒子输入>`，几分钟内 dE 爆炸）；
5. 失控运行先设输出上限再诊断（`head -c` / `-n <nstep_max>` / timeout），本次 26GB 日志属可预防事故；
6. 诊断链：先查初始化行（t=0 的 ds/Gt_drift/SD 块）再查首步轨迹——本轮 ds=inf 在 t=0 行即肉眼可见；修复后验收标准=gf1≡gf0（AR 两体逐位；H4 两体末位差来自两条 ds 公式浮点路径，属预期）。

### 2026-09-14: `sample/input/fewbody_hermite.sh` 与当前 experiment 分支不兼容（存量）

**Mistake**: 按 sample 脚本注释（"Runtime: < 0.1 second"）直接跑 `hermite -t 1.0 -o 2 -G 1.0 triple.stable.lowm3`，plain 与安装版二进制均 NaN abort（`Assertion !std::isnan(integration_error_rel_abs)`），一度干扰新改动的冒烟判断。

**Root cause**: 脚本注释基于 2026-07-21 验证；experiment 分支后续演化（κ 修复、着陆截断等）改变了该输入在默认参数下的行为，脚本未同步。

**Prevention rule**: sample 脚本失效时先跑"已安装生产二进制 + 同参数"对照（本次 `~/bin/hermite` 同样 abort → 存量问题，与新改动无关），再寻找替代冒烟输入（ustabtri H4 命令见 plan §Phase 5）；skill/脚本文档在分支演化后需重新验证。

### 2026-09-15: ds 地板 `max(|t_end|,1)` 钳制在代码单位时间 <1 时退化成 time_error 口径，误杀 812-ulp 着陆步

**Mistake**: PeTar 生产运行（mcluster Kroupa IC，t=0.0039 Myr，二体组 id 34/35）触发 `Error! adaptive ds below time resolution in integrateToTime` 并 abort。dump 显示 H=-8.9e-16（扩展哈密顿量在舍入水平守恒）、gt_drift_inv=0.098（远非 pericenter 大 gt）——AR 积分本身完全健康，却因 ds 在 22 步内从 2.9e-5 塌缩到 6.9e-17 触发地板。直接原因：`dt_step_floor = 4·eps·max(|t_end|, 1.0)` 的 `max(,1)` 钳制——t_end=0.0039=2^-8 时地板虚高 256 倍，被杀的那步 dt=7.04e-16 = 812 个 ulp(time_)，完全可以推进浮点时间且大概率一步进窗收尾。更深一层：`max(,1)` 使地板在一切 |t_end|<1 的运行里恰好等于 time_error 的 clamp 项——2026-09-13 ustabquin 教训明令禁止的 "time_error 口径地板" 从后门回来了。塌缩驱动是着陆重标定 `i==0` 分支的绝对时间比 `_time_end/time_table[k]`（隐含 t_start=0；该组实际从 t≈0.00195 起积，比值错 ~2 倍），在着陆循环里逐次把 ds 压向地板。

**Root cause**: (a) 可表示性判据的尺度取错对象——`time_+dt` 是否推进取决于 ulp(|time_|)，与常数 1.0 无关；Myr 单位下星团早期演化整段都在 t<1 区间，正好落进钳制的放大区；(b) 着陆算术多处隐含 "组积分时间从 0 开始" 假设（`_time_end/time_table[k]`），而 Hermite 调用方传入的组起始时间一般非零；(c) 2026-09-13 的 Prevention rule 第 3 条把 "4 ulp·max(|t_end|,1)" 写成了规则本身，把当时发现的症状当成了正确口径固化下来。

**Prevention rule**:
1. 防御地板的正确口径是 `4·eps·max(|time_|, |t_end|)`（当前时刻与目标时刻的较大者，无 1.0 钳制）；修复后同 IC 完整跑完 100 Myr，能量误差 -7.5e-6；
2. 时间量之比必须以"步起点"为参考（`(t_end - t_step_start)/(table[k] - t_step_start)`），禁止绝对时间直除；循环顶部保存 `time_step_start` 供着陆分支使用；`time_table[k] - t_step_start <= 0`（首子步倒退）时保守减半而非套公式；
3. "X 口径不能用作判据"类教训在写成 Prevention rule 时，要检查新判据在全部参数区间（此处 |t|<1 与 |t|>1）是否真的避开了被禁口径——本条与 2026-09-13 第 3 条冲突即是固化症状的代价；
4. 负时间步缩步分支（pre-sync 与 time-sync 两处）已加 streak 上限（连续 2 次后停止缩减并显式报 gauge 问题）：ds 幅值改不了 gt 决定的符号，restore 后同状态重试必然同样结果——本 IC 实测 0 次触发，塌缩来自着陆比值而非负步长，但保护留存以防其它场景；
5. 诊断此族崩溃时先读 dump 里的 H 与 gt_drift_inv：H≈0 + gt 平缓 ⇒ 积分健康、控制器/着陆逻辑有病；gt 巨大 ⇒ 才是真正的 pericenter 正则化场景；
6. `-DAR_COLLECT_DS_MODIFY_INFO`（PeTar Makefile 中注释保留）一次重编即可区分 ds 修改来源（Large_energy_error / Negative_step / Negative_step_tsyn），先插桩再动控制器逻辑。

### 2026-09-28: 负 dt 的 streak≥2 停止缩减/abort 属过度防御，已撤销（推翻 2026-09-15 规则 4）

**Mistake**: streak 上限（连续 2 次负 dt 后停止缩减并报 gauge 问题，d13b857 降级为 ASSERT）在 PeTar 实际模拟中多次触发 abort；生产构建忽略 ASSERT 后同一批运行全部完成、能量误差无异常——判据在杀健康运行。tsyn 分支的 streak<2 门还会在 streak≥2 后以同一 ds 确定性重放同一状态，直到 step_count_max abort，复刻同一误杀；HARD_DEBUG 构建里该 ASSERT 仍会在良性 streak≥3 上 dump+abort，调试构建比生产更脆。

**Root cause**: "restore 后同状态、g₀<0 ⇒ 缩减改不了符号"的极限论证只在步首 gauge g₀ = ekin − etot_ref < 0 时成立，而真实轨迹状态上 g₀ = U − ΔE > 0（无 bug 恒成立）；负 dt 是大 ds 把组合子步的 gauge 采样到偏离轨迹中间态的数学现象（hyperbolic pericenter + 高阶组合的大正负 CK 系数），缩 ds 使子步收敛回真实轨迹、dt 恢复为正，所需次数可以 >2。streak≥2 被误读为"卡死"，实为"还没缩够"。

**Prevention rule**: 负 dt（pre-sync 与 tsyn 两分支）一律无条件缩 ds；终止只交给既有兜底（ds 地板/下溢 abort、step_count_max abort——仅真 bug 类 g₀<0 触发，届时 dump 中 gt_drift_inv<0 可直接辨认）。从极限论证推出"不可能自愈"的结论，必须有一起实测卡死案例支撑才能固化为 abort 判据。

### 2026-09-28: correctSlowDownEnergy 快照取在调用方更新 epot_sd_ 之后——慢同步每事件漏记 Δepot，etot_sd_ref 漂移致 log() 越界 NaN（fewbody_hermite.sh abort 根因，已修复）

**Mistake**: `fewbody_hermite.sh`（`hermite -t 1.0 -o 2 -G 1.0 triple.stable.lowm3`）稳定复现 `ASSERT(!ISNAN(integration_error_rel_abs))` abort（t≈0.33；9 月 14 日安装版同炸）。-O0+gdb 诊断链：条件断点监视恒等式残差 R=(ekin_sd_+epot_sd_)−etot_sd_ref_（应≈0）→ 首次 <−1e-12 于 t=0.0617 → 残差出现时刻前停下 → `etot_sd_ref_` 硬件观察点+条件 → 单次写入泄漏 −9.8e-9，写入者为 correctSlowDownEnergy 全量路径 `etot_sd_ref_ += de_sd`（由步中 syncTreeSlowDownAndDs←integrateToTime:2961 触发）；数百事件后 R→−1.87e-4，g_sd=ekin_sd_−etot_sd_ref_ 过零，H=log(负数)=NaN。

**Root cause**: syncTreeSlowDownAndDs Step 7 先执行 calcAccPotAndGTKickInv()（更新 epot_sd_，含 κ_in 变化的嵌套标定跳变），之后才调 correctSlowDownEnergy——后者入口取 before 快照时 epot_sd_ 已是新值，Δepot 永远量不到，de_sd 只补了 Δekin（calcEKin 在函数内、快照之后）。触发频率放大器：hermite 组树根节点 stab 保留构造默认 DBL_MAX（该初始化路径未跑 stableCheckIter；物理真值≈0.015），updateBinarySemiEccPeriodIter 的 `stab>1.0` 门恒真 → 每个轨道周期执行一次步中 sync；ar 驱动 stab 正常（<1）无周期 sync，故修复前后 ar 输出逐位不变。诊断中被推翻的两个中间假设（避免重蹈）：(1) "ar 样例无 AR_COLLECT_DS_MODIFY_INFO 导致零事件是插桩假象"——补装插桩后确认 ar 确实无事件；(2) "缩放路径根-κ 与嵌套-κ 约定混合是根因"——条件断点证明该路径在整个失败运行中从未执行（`_force_full_recalc` 恒 true）。

**Prevention rule**:
1. 能量记账 de_sd 类增量的 before 快照必须在任何重算之前取——"调用方先改、被调方入口才量"的结构必然漏项；修复：syncTreeSlowDownAndDs 在 force sync 前快照 ekin_sd_/epot_sd_ 并作为必填参数传入 correctSlowDownEnergy；
2. 修复验收：hermite 冒烟跑通 t=1.0，Large_energy_error 从每块步爆发（err/max 1e6-1e7）降至 4 次边缘事件（1.7e-10~2e-9，一次减半即恢复）；ar.logh.ttl.sd.cm 与 ar.logh.sd.cm 修复前后逐位一致；
3. 慢速记账类 bug 的诊断模板：恒等式残差条件断点定位首发时刻 → 该时刻前停 → 成员观察点+条件继续 → bt 即写入者；比纯静态读码快一个量级（本次 6 次 gdb 会话定位）；
4. 遗留（未修）：hermite 组树创建路径 stab 未初始化（DBL_MAX）把稳定层级当永不稳定处理，每周期空跑 sync——性能损耗，且正是它把记账漏洞暴露成 NaN；后续应在组初始化处补 stableCheckIter。

### 2026-10-19: κ 时变系统的每步 H 误差是速率型(∝dt)——ds 控制器误判为截断误差塌 5 个量级并被 0.5×/1× 死区带钉死（PeTar "restart 磨洋工" 机制根因，gdb 实测）

**Mistake**: PeTar functional bse 的 10⁶ 步磨洋工（每 Hermite 调用 ~7e5–1e6 AR 子步,反复撞 `ar-max-nstep`）最初被归因为"restart 后 slowdown 冷态"。用 `petar.hard.debug` 位级重放 `data.dump_large_step_ar_n3_*`（一步 5.54e6 子步复现）+ gdb 在 `integrateToTime` 内 ignore-count 采样平衡态、两次采样差分能量分量后定案：slowdown 完全正常（κ_in≈1.3e6 顶在 timescale 帽上,SD_org~1e12）,塌的是 **ds**（自然值 8.3e-4→平衡值 1.3e-8）。

**Root cause**: 配置=超紧双星(P≈1.1e-8)+近抛物线慢速第三体(e≈1.001, r≈4e4·a_in 徘徊 ~1 时间单位)的三体组;第三体轨道相位驱动 ts_in 故 κ_in 以相对速率 ~50–100/单位时间持续漂移;sd 能量记账(ekin_sd_/epot_sd_ ∝1/κ, etot_sd_ref_ 追踪更新)每次更新残留 ~2% 增量 → 每步 |H−H_bk| = 漂移率×dt_step,**随 ds 线性缩放**(实测斜率恒定 ~0.6:err 3.3e-6@ds5.4e-6 → 6.5e-9@ds1.3e-8),不是截断型(ds^order)。控制器只会一招(缩 ds),缩到每步误差 <e_err_ar=1e-8 才停(此时 ds 已低自然值 5 个量级);而增长门(:3470)要求误差 <0.5×max、缩减门(:3332)在 1×max 触发——平衡态误差 6.5e-9 落在 (5e-9,1e-8) 死区带内永不回升(全部 19 次警告的每步误差都在带内)。物理能量交换比观测漂移小 ~10¹³ 倍(pert_out/pert_in≈6e-17),漂移纯属记账——与 2026-09-28 correctSlowDownEnergy 修复同族,κ 时变下仍有残差。

**Prevention rule**:
1. ds 控制器的误差信号必须区分速率型与截断型:对系统性 dH/dt 分量先行估计扣除,或按误差随 ds 的缩放指数在线判别;并给 ds 设自然步长下限(按 P_eff),速率型误差不允许把 ds 无限压低。
2. 增长门(0.5×max)与缩减门(1×max)不对齐构成死区带——任何误差≈rate×dt 的系统必被钉死在带内;至少对齐阈值或加逃逸计数。
3. 诊断模板(本次 6 次 gdb 会话提炼):`break symplectic_integrator.h:3231` + `ignore N` 跳到平衡态 → 打印 ds/err/κ/能量分量 → 两次采样(隔 ~200 步)差分定位携带漂移的分量;比读码推测快一个量级,且直接证伪"κ 冷态"假设(采样即见 κ 顶帽)。
4. 与 09-28 条联动:凡动 κ 的路径(syncTreeSlowDownAndDs/correctSlowDownEnergy/κ cap 变化)都要做"κ 时变注入多大 H 漂移"的账——本次表明残差足以主导误差信号。
5. **修复(2026-10-19 已实现,`integrateToTime` 速率型漂移分离)**:每步算完 H 后维护符号化漂移率 EMA `h_drift_rate_ema_`(前 10 个样本跑步均值、之后 α=0.1,每完成步更新),误差信号改为 `integration_error_eff_abs = max(0, |H−H_bk| − 1.5·|R̂|·dt)`(≥3 个样本后生效),缩减门与增长门都改用 eff(增长门内 ratio 用 eff 并加零除守卫);真尖峰(近心点)误差 ≫ rate·dt,行为不变;警告输出新增 `|Int_err_eff/E|` 与 `|H_drift_rate|` 字段。验证:确定性 dump 重放 5,540,018 → 16,393 子步(338×,0 警告,dE 同量级且略优);第二实现(34.87 双星)dump 整簇 183 子步;干净运行同 seed 重跑轨迹有微差(自适应路径分岔,预期)但守恒账目更干净(旧版一次 dE_SD/Etot_SD≈202 爆发,新版 ≤1.2e-4);PeTar validation T1–T4 全过。剩余开放:κ 时变记账残差本身(~2%/更新)未除,见 plan。**【2026-10-21 更新:本条的补偿架构已被根治方案取代,EMA 机制整体删除】**两个上游根因修复后,EMA 成员/更新块/eff 信号/打印列(`|Int_err_eff/E|`、`|H_drift_rate|`)全部从代码中移除:(a) SD 参考的扰动功记账改为 κ 加权(`kickEtotAndGTDriftTreeIter` 用 `vel_sd`,与 S 的梯度严格一致;逐步 A/B 实测速率信号中位数 1.06e-4→6.6e-8,~1600×);(b) 控制判据改用规范不变的每步能量误差 `control_error_abs = |ΔR|/max(|ref|,|epot|)`——κ 重标只重整 H 规范(实测 72% 步同号 0.97 的"速率"即此伪影),ΔR 按构造免疫。旧判据离开 EMA 会真实磨死(rp=0.35 重现 900s 超时);新判据无 EMA 下 4/4 完成、0 rebase。本条保留作为速率型诊断方法论与"补偿可被根治取代"的完整案例;后续演化见 docs/etot_sd_ref_corruption_fix_notes.md §Fix(授予层修订 + NaN 探测器删除)。
6. **κ 漂移机制与放大器边界(同日深挖,2026-10-20 完结)**:κ_in 顶在**漂移的相遇时标** ts_in(入侵体+场星相遇,簇内 0.0142<ts_max),dκ/κ/dt≈106/单位;E_sd 漂移 = 记账重标度恒等式 dE_sd/dt = −(dκ/κ/dt)·E_sd(数值精确:106×0.93≈98 vs 实测 94)。**最终根因(两环节闭合)**:(a) 帽身份——两侧上下文 inner stab=0、同为 t_min 帽、同一代码路径每步更新(硬件观察点回溯证实;standalone 瞬态期 κ 每步 +3.6% 漂移更快),无帽切换;(b) 放大器 = **perturber 表本身**:H 误差估计量只含内部能量、不含扰动势项,外部 perturber 与群的真实能量流 W 每步以 |ΔH|≈W·dt/|E| 出现——速率型误差,缩 ds 无解;无 perturber 时 W=0、误差为纯截断 ~2e-11;standalone 复现:同 IC 加大 `--r-neighbor-over-group`(10/30)填充邻居表后误差跳至 3.5e-8 且 Large_energy_error 出现——**此前 80 粒子仿真"干净"是因默认邻居半径下组邻居表为空(无效对照)**。量级全部自洽:簇内 W≈0.2-14/单位 ↔ 形成期 err 3.6e-5(dt 3.7e-4)/平衡期 6.5e-9(dt 5.6e-9)。诊断教训:(i) 对照实验必须核对**生效条件**(邻居表内容、调用窗口期——默认 dt-max 会跳过瞬态,早前 kdkpert/独立测试均因此无效);(ii) "平均做功太小"不构成排除——控制器对**每步增量**反应,不是均值;(iii) EMA 修复扣除的正是缺失的开系统能量流,属原理性修正;备选方案(守恒量中纳入 epert)会全局改变误差语义。

7. **自制 IC 验证闭环(2026-10-20,HardDump 克隆法)**:克隆 dump 二进制布局(PtclH4 步长 240B,mass@0/pos@8/vel@32/bin_state@56/r_in@224/r_out@232)替换粒子记录做"种子×激活子"分解:真三体单独=57 步干净;**真三体+16 颗自制合成场星 = 旧版 16,062,968 步(3 警告)vs 修复版 1,245 步(12,900×,0 警告)**——自制 IC 成功触发速率型事件且修复确证有效;合成三体(同标称几何,近抛物线)+真实场 = 764,891 步新旧**完全相同**(合法近心点成本,修复正确地不动它)。结论:种子=真实三体的刀尖态(入侵体勉强双曲、在 ~4e4·a_in 处以 v≈v_esc 徘徊——混沌俘获的产物,标称几何的合成三体落不进这个角,故 35 组合成配置零触发);激活子=任意足够的外场。**放大器=changeover 对扰动力的 r 依赖加权(中和实验定案)**:同种子同场、仅把成员 r_in/r_out 放大到 1.0/1.2 使全部场星处于 k=1 满权区(力更强、仅消除 r 调制)→ grind 消失(16,062,968→650 步,24,712×)——速率型误差地板由 `calcAcc0WTwo` 加权扰动力的逐步调制注入;standalone 样例交互层无 changeover,故**无法完整复现**(同种子+场只到 err≈2e-7 尖峰:AR_KDK_PERT 贡献 6×,TTL 在样例中无效),距 PeTar 级连续 3.6e-5 差 ~170×。诊断方法论:(i) HardDump 二进制可整段克隆重组(杂交实验比再生成 IC 更快定位载体);(ii) "合法昂贵"与"病理昂贵"必须用新控制器做判别(旧版成本高≠速率型;修复版不降的成本=合法);(iii) petar 完整求解器对紧凑合成系统的 r_out 自动推导会被紧双星塌缩(r_out~1e-6),CLI/par 覆盖又被启动重推导覆盖——PeTar 层的自制实验走 dump 重放而非求解器直跑;(iv) 中和实验要避免退化参数(r_in=r_out 会 abort;r_out>r_search 违反不变量),并确认"中和后力更强而病灶消失"以排除强度混淆。

9. **两类边界异常的定性(2026-10-20,4 体扫描;b 项 2026-10-20 晚研究修订)**:(a)"修复版更差"=混沌彩票非缺陷——修复改变早期 ds 决策→刀尖散射系统蝴蝶分岔→该实现内双星被瓦解(semi<0,e=2.15,树打乱,ds_init≈35 荒谬)→打乱的树击败**任何**控制器(rp=0.4 新旧逐位同 abort;rp=0.2 旧版也 grind);完成运行守恒同量级(3% vs 9%)。(b)"震荡型 ds 地板 abort"(rp=0.35-0.5、5.0,新旧逐位一致)=**预存控制器策略漏洞(全量写入归因实测定案,2026-10-20 深夜;推翻当晚早些时候的"de_sd 记账失准"假说)**:相遇把内双星抽到 e=0.9955(近心距 1.9e-9)→近心俯冲期间 κ(~5e4)剧变→**先说被推翻的**:条件观察点抓到的 `etot_sd_ref_ += de_sd`(`symplectic_integrator.h:1697`,−946→+988 过零写)曾被当作"腐化写入"——全量 701 次写入归因(bp+逐次打印)证明该写**良性**:所有写入皆 force-sync,`de_sd ≡ S_post−S_pre`(S=ekin_sd+epot_sd)精确到 1e-9 相对,每次写入**保持**残差 R=S−ref 不变;过零时 R **早已**是 −20407(kick 写入 Σ=−5.7e-4 亦排除)。**真实机制**:`etot_sd_ref≈S` 不是记账不变量而是积分误差规范(getDESlowDown/dE_cum);残差由**已提交的单步**注入——致命步 step_count=524(t=0.00128094584,dt=7.1e-12)一步 dR=−2.75e4(|S|的 0.4%),仅恢复 +4.9e3 后 R 冻结 −2.05e4。控制器没抓住的原因:`fix_step_option=later`(`information.h:516`,`bin_root.stab<1.0` 分支,d45b383 2021-05 引入)在组成型即设上(424 次重申)并**同时关闭两条误差缩减路径**(仅 `none` 缩减;`always` 按设计跳过;`later` 静默穿透)——近心期每步 |H−H_bk|≈1e-6..1e-5,超 ar-max-error(1e-8)百到千倍却全部提交;stab=1.35e-4 判"深稳"是 `stableCheckIter` 的 apo/peri 盲区(`peri_out=semi*(ecc+1)` 名为 peri 实算 apo,e_out 仅进 ^(1/6) 项,ecc=0.9995 的根近心 8.9e-6=22·a_in 完全不可见);ds 重估也救不了:静默门(×3 可复现性)在候选翻腾时全部 DEFER,成本阀需 g_func_on(此处 ar-g-func=0),安全阀因近心 gt 爆炸 n_live 巨大永不触发——ds 从成型到 abort 冻死在 0.0087518。**迟爆 NaN 链**:俯冲后 κ[0] 回帽(→49575),|epot_sd|=|E_in|/κ 随之缩小,t=0.0012895 时 20379 < |R|=20400 → num=ekin_sd−ref<0 → ln(negative)=NaN → NaN 分支减半 ds(误差已提交进历史,结构性)→地板 abort;log 形式还压缩信号(0.4% 注入只显 |dH|~1e-5)。新旧逐位一致另有解释:两版在 `later` 下都从不缩减。修复方向(plan 已更新):(i) `n>2` 分支给 `later` 加双曲/高 e 守卫(c3ce7b0 已给 2 体加过,n≥3 漏掉);(ii) 结构性 NaN 防御:有限分量下 num≤0 → 重置参考+记账+告警,不进减半循环;(iii) stab 的 apo/peri 缺陷单列决策(动它=全局改组管理语义);(iv) **与 2026-10-19 速率修复的互作用须在重现器上验证**——平滑俯冲的 dH 系统同号、dt 塌缩,可能被 EMA 当"速率"扣除(其"真尖峰≫rate·dt"前提对平滑欠解析失效)。判别手法沉淀:**新旧逐位一致的失败=预存问题(修复未激活);分岔后单侧失败=先查轨迹是否已物理分家(树结构/成员/守恒),再归因控制器**;NaN 定位三板斧:abort 帧成员打印(log 参数逐个验符号)→ 条件观察点(`watch var if var>0` 直达变号写入)→ 写入行回溯;**新增第四斧(方法修正)**:变号观察点抓到的是"过零穿越"不是"腐化写入"——残差先于变号时就已存在;归因必须**全量打印所有写入者**(含 R 快照)用相邻写入差分做预算分配(kick 份额=Δref−Σde_sd),或直接问"R 在哪个区间增长";另:`etot_sd_ref≈S` 违约≠记账 bug——它就是能量误差表,先查控制器门控(`later`)再查记账。

8. **最小系统定位(2026-10-20,单扰动星扫描)**:真三体+**单颗**静态扰动星(m=1,+x 方向,其余全部旁置),成本随 r_p 呈干净钟形:0.03/0.05(k=1 深区)=774/546;0.15/0.3/0.5/0.9(过渡带)=1.3e4/5.7e5/**2.07e6**(峰值在带中央)/4.5e5;1.5(k=0 外区)=53(=三体单独基线);m=4 与 m=1 成本几乎相同(与强度无关,纯调制);同位置中和 k(r)→43(基线)。修复版在带内 17-167× 治愈并保留合法成本梯度。触发条件最终版:**刀尖态三体种子 × ≥1 颗处于成员 changeover 过渡带(r_in<r_p<r_out)的扰动星**——k(r) 对扰动力的逐步调制通道。方法沉淀:最小系统(减到单变量)+ 分区扫描比多星场更能钉死条件;静态扰动星(窗口内自由落体可忽略)把调制源唯一化为组成员的运动。

### 2026-10-21: 防御性探测器的存在性用裕度扫描裁决——判据更换后被完全覆盖的旧防御即删;丢弃记账残差的修复必须物理量门控

1. **Mistake**: 控制判据更换(`control_error_abs`)后保留旧的 H-NaN 探测器,并在存在性争议中先构造注入实验证明"分支能触发"来辩护其保留——经过分类→门控→LogH-only→删除四轮评审才识别出冗余。注入实验只证明分支可工作,不证明事件自然可达,两者被混用为存在性证据。
2. **Root cause**: 探测器必要性随机制演化漂移。新控制器接管真实能量误差后,NaN 探测的全部用例被两条既有路径完全覆盖:controller(ΔR 判据,有限量,真实误差 transient 携带 |ΔR|=O(|epot_sd|) 必触发,restore 同时从完好 backup 治愈参考——注入实测 control_error_abs=1.68、ref 逐位恢复)与负 dt 行程(LogH 的 dt 符号=num 符号,域越界自带检测,同事后点同药方;committed 违规有界磨步 ~1e3 次到 ds 地板修复)。"能构造出来"≠"自然可达":裕度扫描(28,217 步逐步记录 num/|epot_sd|/R)实测健康运行离翻负 ≥4.6e6 倍,且 κ 封顶使分母塌缩有界。
3. **Prevention rules**: (a) 判据/机制更换后必须审计所有旧防御的覆盖关系,被完全覆盖即删,不以"保险"名义保留;(b) 存在性争议用裕度扫描量化自然可达距离,注入实验只用于验证分支行为,不得作为保留依据;(c) 丢弃记账残差类修复(rebase/重置参考)必须以物理能量误差门控(超阈 abort+dump,如 abortSdGaugeRepair),规范量(NaN/log 域)只做诊断打印;(d) 数值参考的再校准点应与 gt 重锚、时钟再锚定同族设计,由健康谓词触发而非定时。
4. 验证方法论沉淀:确定性 A/B 用日志逐行 diff 证明行为不变(比二进制 cmp 更抗构建元数据噪声);gdb 两级断点(冷锚点武装热断点+计数自退)在 -O3 -g 二进制上可做受控状态注入,每步打印的规范裕度扫描是"过度防御"争议的裁决手段。

### 2026-10-22: `Neighbor::r_min_mass` 构造与两处重置均缺初始化——NaN 堆垃圾使近邻选择永久中毒(GH issue #2,已修复)

1. **Mistake**: `H4::Neighbor` 的 `r_min_mass` 在构造函数初始化列表、`clearNoFreeMemNoResizeNeighborAdress()`、`resetNeighbor()` 三处全部缺失,而 `checkAndAddNeighborSingle/Group` 首次比较即读取(`_r2*r_min_mass < r_min_sq*mass`)。外部报告(GH issue #2)后用 placement-new 到受控垃圾内存的微测实证分档:垃圾为 0/有限值时无害(`r_min_sq` 每轮重置为 DBL_MAX 占绝对主导,首个正质量候选必被接受,argmin(r²/m) 正确;`neighbors.reserveMem` 只在初始化 `new[]` 一次,构造函数跑过但该成员留堆值);垃圾为 NaN 时比较永假 → `r_min_index` 永为 -1,且 `resetNeighbor()` 不清它使 NaN 跨轮存活——该粒子永远无法经近邻路径成团,静默、依赖堆布局(不可复现性来源)。下游 `checkNewGroup` 的 `j<0 continue` 保证不崩溃,纯正确性/可复现性风险。issue 第二项(`merge_mask` 按活跃组数定长)已在 ed6eb16 修复。
2. **Root cause**: 类成员部分初始化——比较用的质量字段加入时未同步全部构造/重置点;NaN 与一切比较为假的语义绕过了"首候选种子+DBL_MAX 哨兵"的自愈机制。稳态(stale 有限值)本无害的假象掩盖了首轮窗口。
3. **Prevention rules**: (a) 新增类成员时 grep 该类全部构造/clear/reset 函数同步初始化,比较表达式左端读到的成员必须有与输入无关的确定初值;(b) "未初始化读是否真问题"用分档微测定裁(0/有限/NaN 三档 × 修复前后),不以"通常堆是零"辩护;(c) 修复取 `r_min_mass(0.0)`(三处),0.0 恰是占主导的既有良性语义——零质量候选本就不会胜出(`_r2*0 < r_min_sq*0` 为假)且 `checkNewGroup` 另有 mass==0 跳过,故数值行为严格不变。

### 2026-10-22: BTLogH ds 估计器吃进未同步树(槽位复用残留 `period=DBL_MAX`)× hermite 块前无 gate 直提——乘积公式一次 denormal 提交即 abort(已修复+验证)

1. **Mistake**: `--ar-g-func 1` 的 N=1000 基准在 t≈18.5 Myr abort(`adaptive ds below time resolution`,ds≈1e-311 denormal、gt 健康 ≈4e4),第一读误判为"真分辨率墙"。instrumented 复跑(`SDAR_DS_TRACE`,env 门控插桩)证明是 ds 决策缺陷:denormal 候选来自估计器本身(`[DSEST] period_prod=5.777e+304`,`period_prod/peff_min = 1.7977e308 = DBL_MAX`——某叶子层 `calcEffectivePeriod` 恰好返回构造默认值),而非反馈半减链或 sd 规范退化修复路径。
2. **Root cause**: 三层叠加,缺一层都不 abort(全部实测于 `bench-n1k-arfix/g1t.log`):
   - **状态一致性**: `H4::checkBreak`(hermite_integrator.h ~1951/1967)每 block 为每个活跃组重建二叉树(解组判据评估)但**不**重算 slowdown;`generateBinaryTree` 走 `resizeNoInitialize` 复用槽位,椭圆新拟合的节点可携带双曲时代的 slowdown 残留(`period` 留构造默认 `NUMERIC_FLOAT_MAX`,`pert_in`<0——实测毒叶 semi=+1.3e-3 / `sd_period=1.8e308` / `pin=-6356`)。`calcSlowDownInnerBinary` 的 else 分支(`setSlowDownFactor(1.0)`)只设 κ 不设 period,是残留的源头;`calcEffectivePeriod` 椭圆分支无任何"period 未设/非有限"守卫。
   - **无 gate 通道**: H4 积分循环(hermite_integrator.h ~2694)在每次 `integrateToTime` 前直接 `calcDsAndStepOption`——绕过 quiescence gate,把上述不一致树上的 denormal 乘积(ds = ds_prod·P_eff_min/period_prod = 5.8e-5·3.2e-4/5.8e304 ≈ 1.2e-311)**无条件提交**进 `info.ds`(`ds_est_prev` 都不更新)。
   - **gate/钳位交互**: `integrateToTime` 入口 sync 产生健康候选 0.144,但 ×3 复现性对 prev=0.796 判拒(5.5×)→ DEFER **盲目恢复 committed ds**(即垃圾值);`ds[0]` 已按它初始化,随后被接受的 0.144 只经 `min(ds[0], info.ds)` 进入——min 钳位保住垃圾 → 循环顶地板检查 abort。gate 的"restore 是安全的"假设只对"committed ds 都经过 gate"成立,被上一层违反。
3. **Prevention rules**: (a) 估计器消费的每棵树必须处于"元素拟合与 slowdown 数据同一次刷新"的一致状态——任何 `generateBinaryTree`/元素 refit 之后、下一次 slowdown 重算之前,存在消费窗口就要么关窗(先 sync 再估),要么让估计器对未设状态免疫(`calcEffectivePeriod` 对 `period>=NUMERIC_FLOAT_MAX`/非有限回退 Kepler period;`calcSlowDownInnerBinary` 两个分支都设 period,κ=1 ⇒ P_eff=P_kep 语义不变);(b) 同一估计函数的调用点必须全数过 gate——新增绕 gate 的"方便调用"(如块前预提)就是给垃圾候选开后门,审计 ds 提交路径时 grep 全部 `calcDsAndStepOption` 调用点而不是只看 gate 内那一个;(c) DEFER-恢复与 `min()` 钳位不得保住连时间分辨率地板都过不了的 ds(×gt 后 dt < ulp 地板的 committed ds 在下次循环顶必 abort,恢复它等于延迟引爆);(d) 诊断插桩要用 env 门控(`getenv` 一次缓存)+ 极端值触发树 dump(每层 semi/ecc/sd_period/κ/peff/pin/pout),一次复跑即锁定毒层——本次 4 分钟复跑 + 三行算术(`period_prod/peff_min`)完成全部归因。
4. **修复落地(2026-10-22,同日验证)**:最小方案(创建时估计恢复原始设计——git 考古 `a6ba155` 证实 hermite 的 ds 估计原本就在组创建处,循环内位置是 g-func 重构漂移;`initialIntegration` 全历史从未内含 ds 计算,无禁止放回的理由):(i) `getEffectivePeriod` 加 `ASSERT(period != NUMERIC_FLOAT_MAX)` tripwire;(ii) `calcSlowDownInnerBinary` else 分支 `semi>0` 补 period(双曲留默认给 ASSERT 执法);(iii) H4 循环每 block 无门估计删除(`#ifndef AR_SLOWDOWN_TREE` 保留——无 slowdown 状态可失配),首估移入 `AR::initialIntegration`(同时堵住组槽位复用继承旧组 `info.ds` 的隐患),驱动层重复估计移除。每 block 估计被有意放弃:ds 重估按 gate 设计本就是事件驱动,事件间由步内误差控制器+单向 valve 覆盖。**确定性验证法(snapshot 重启重现器)**:从 abort 前最后一个 snapshot(`-i 0` 二进制重启)重启,修复前二进制逐位复现 denormal abort(ds=9.64305e-312),修复后 exit 0——比重跑全程快两个量级且不受混沌分叉影响。全套验证:snapshot A/B、T8 22/22、N=1000 BTLogH 全程 t=30 干净完成,能量误差与同 IC 的 LogH 全程平价(1.1e-6/步 vs 2.5e-6/步)。5. **归因纪律(2026-10-22 晚,双重误判教训)**:对 N=1000 混沌团簇的"能量误差回归/磨步增加"做单次实现的跨二进制比较**不是有效归因**——同一缺陷类在不同轨迹上的表现方差远大于修复的真实效应(实测:同快照同轨迹重启 A/B 中,修复前二进制反而更糟 cum −12,502 vs −252,完全反转全程印象;另一次"F1 高 e 欠分辨"归因的灾难组经查全椭圆、与所疑改动零交集)。**Prevention rules**:(a) 混沌系统的修复效果归因必须用确定性重现器(单事件 snapshot 重启/dump 重放)或多种子统计,全程单跑对比只做线索不做结论;(b) 归因前先解剖"出问题的系统是什么"——打印其轨道根数、κ、层级结构,确认所疑改动的代码路径是否真的触碰它(全椭圆组 vs 双曲改动 = 零交集);(c) 混沌轨迹上 warnings/事件计数的大幅波动(0 vs 168)本身是轨迹方差的表现,需受控重启分离"状态决定"与"二进制决定"两种成因。

### 2026-10-28: 新增树走查必须对齐兄弟走查的退化态守卫——零质量成员是并合后的常规状态

**Mistake**: BTLogH 默认化门禁（T9 replay9）首次暴露 ≥3 成员组内 BSE 并合状态：`processOuterNode` 对零质量成员（并合 ghost，留在组内直到 H4 解组，被 `generateBinaryTree` 挂到最外层）无守卫，`ASSERT(r_sep>0)` 在 r_sep==0 处 abort。历史 BTLogH 验证矩阵（N=1000 基准、T7/T8、功能冒烟）从未覆盖“组内并合”状态——功能 merger 案例的并合恰在 2 体组（不走 processOuterNode），纯属侥幸通过。

**Root cause**: 三个 BTLogH 树走查（`processOuterNode`/`multiplyDsByNodePotentials`/`calcBLogHDsIter`）中两个带 `m1>0&&m2>0` 守卫，`processOuterNode` 漏写——新增走查时未对照兄弟实现做退化态审计；而零质量 ghost 是并合中断后的**常规**中间态（AR 侧 count_mass==2 分支有意保留，H4 解组才移除），不是罕见异常。

**Prevention rule**: （a）新增/修改树走查时，grep 兄弟走查的守卫集（零质量、semi 符号、r_sep 退化）并对齐；（b）验证矩阵必须包含“≥3 成员组内并合”状态，2 体组并合不覆盖 `processOuterNode`；（c）语义陷阱：节点因子 G·m1·m2/r 在零质量时为 0，必须**跳过**而非乘入——乘零会把乘积形式 gt_kick_inv_ 整体归零。

### 2026-11-03: 冲量式速度突变的中断记账必须精确到二次项——natal kick 的 ½m·v_kick² 漏账造成 PeTar Error_PP 一次性跳变 1e3–1e5

**Mistake**: BSE 双星 SN（质量损失 + natal kick 368–498 km/s）后，PeTar `Error_PP_cum` 出现一次性 +1e3~1e5 跳变（用户 55 个 run 中 19 个，前 45 Myr 内）。曾被怀疑为 `-s` 步长分辨率问题，但减半 `-s` 不收敛（wide0.9 case 在 1/1024 仍跳 +8.2e4），跳变大小混沌不可复现——与截断误差的行为不符。

**Root cause**: interrupt 的 c.m. 动能记账（`hermite_integrator.h` 与 PeTar `hard.hpp` 两处 `de_kin`）对 Δv 线性化（½·dm·|V|² + M·(Δv·V)），为恒星风（Δv≈0）设计；natal kick 时 |Δv|~v_kick（377–510 pc/Myr），缺失的二次项 ½·M·|Δv|² 为 kick 动能量级（0.5·m_ns·v_kick²）。实测能量（cluster 系全员速度）含它而参考永不含 → 跳变与 kick 动能精确相符（插桩复现：+145,183 vs ½m·v²=145,175）。SD 规范因 `calcEKin` 把中断后 root-CM 动能计入 `ekin_sd_`（仅 SD 侧）而恰好记账，故部分事件呈两规范 ±等值反号指纹。修复=两处 `de_kin` 补二次项；merge 与 change 两变体 `Error_PP` 均归零（reproducer: /home/lwang/localdata/debug/petar_estep_1863e，2026-11-03）。

**Prevention rule**: （a）任何冲量式 modify（natal kick、瞬时并合反冲）进入能量参考时，credit 必须用精确式 ½·M_new·|V_new|²−½·M_old·|V_old|²，禁止对 Δv 线性化；（b）新冲量事件上线时用"跳变≈½·m·v²"指纹做回归断言；（c）SD 规范二次项必须按 interrupt 分支门控：change 分支的 AR 侧 `de_sd` 已记同一反冲（`ekin_sd_` 的 root-CM 项），Hermite 层再加会恰好重复记账（wide0.9 实测残余 −14,111 = `ekin_sd_new − ekin_new` = ½·M·|v_root|²）；merge/destroy 分支因 AR 侧 SD 参考被清零而丢弃该 credit，必须由 Hermite 层补——故 SD 侧仅 merge/destroy 记二次项（物理侧两分支都记）。（d）（2026-11-03 晚间跟进，已修复）(c) 的 change 分支门控只在 **H4 簇内组**上自洽：事件后首个 AR kick step 的 per-step rescale `ekin_sd_ = ekin_*kappa_inv` 会**无记账地丢弃** root-CM 项（测量侧），而组保持绑定（κ≫1、不 break）时 `de_sd_change_cum_` 里的 +root credit 无人回收 → `Error_SD` 一次性 −(root-CM 动能)（oracle：wide0.9 path_test，κ 66063→1420668，−76,919.37 = −½M|v_root|² 精确）。κ=1/瓦解分支由 break 记账回收、孤立双星（sym_int 路径）不经 H4 记账——两者本就干净，与 κ 加权无关（原"κ 加权不一致"假设被插桩否定：两侧内能部分权重一致，贡献 ~0.1）。修复=H4 诊断层 `sd_kick_credit_pending`（change 中断记录、`accumDESlowDownChange` 消费时减一次、merge/destroy 与 break 清零不减），机制与验证记录：`docs/etot_sd_ref_corruption_fix_notes.md` §"SD-gauge weighting of impulsive natal-kick energy"。

### 2026-11-03: PeTar BSE kick 抽签在 OMP 下逐 run 不可复现——跨二进制 bit 级 A/B 对 kick 事件无效，验证必须按"实现族"做

**Mistake**: 为验证 SD 残余修复，对同一输入（相同 snapshot + 相同 `data.13.randseeds`）重跑同一场景，kick 抽签结果不同（|vk| 153 vs 465 pc/Myr；第三次又复现 153 的实现）。一度怀疑修复改变了 RNG 或动力学；种子文件 md5 三方一致、事件前 `v1pre` 逐位相同——分叉点恰在 kick 抽签本身。

**Root cause**: BSE 随机数取自 per-thread 的 parallel-RNG 流；哪个线程处理哪个组、以及同线程内各组 BSE 调用的交错顺序受 OpenMP 运行时调度影响，逐 run 漂移 → 同一事件的抽签来自流中不同位置。`--rand-seed` 在重启时被强制覆盖（`petar.hpp` 无条件 `seedfile = <input>.randseeds`，CLI `--rand-seedfile __NONE__` 也无效），扫种子只能直接改 `.randseeds` 文件内容（4 个 uint64，python 精确大整数加法，awk 的 `%d` 会毁掉 >2^53 的值）。这与用户"跳变大小混沌不可复现"的观察同源。

**Prevention rule**: （a）kick 类随机事件的跨二进制比较不能做 bit 级 A/B——用"实现族"验证：批量重跑收集 (κ_post, 路径, 残余) 三元组，按状态分类断言（κ>1 persisting / κ=1 / change→merge 各族全干净才算过）；（b）oracle 狩猎最便宜的路径 = 从事件前最近 snapshot 重启（~3 min/run）+ 逐 run 微扰 `.randseeds`（每次扰动给出新 kick 实现），比全窗口扫描快一个量级；（c）`Error_SD` 类 bug 的实现空间要按**记账路径**分层采样（H4 簇内组 vs 孤立双星 sym_int），不只按 κ——本次 bug 只活在 H4 路径 + κ>1 + 不 break 的交集里，单扫 κ 会漏；（d）header-only 库对翻译单元的**任何**改动（哪怕只加一个算术惰性的成员）都会经 codegen/对齐改变浮点结合顺序，诊断列在 1e-3~1e-7 量级混沌发散（主能量列仍 14 位一致；实测 triple case：哑成员对照组与 pre/post-fix 两两互差同量级 1.1e-3/6.0e-3/7.2e-3）——"旧 run 与新二进制 bit 一致"不存在；归因"差异来自逻辑还是布局"必须用哑成员对照组（同尺寸成员、pre-fix 代码），不能只做两边 diff；（e）merger/dsm 模式测试必须显式传 `--detect-interrupt 1`（默认 0，中断检查整体静默关闭——表现为"碰撞不并合、无任何中断记录"，极易误判为代码缺陷）；（f）多线程下 cerr 插桩交错会把科学计数法片段误配成状态码（`status=2.49e-12`），统计状态必须带尾随分隔符的正则，否则得出假阳性的"覆盖已闭合"。

### 2026-11-06: 【运行时开关的入口覆盖与触发证据】同一积分器有多条驱动入口——挂点必须覆盖实际模式，“结果不变”先怀疑没触发

**Mistake**: ecc-auto-step 守门（当时名 peri-guard；`docs/ecc-auto-step_notes.md`）第一版只挂在
`integrateToTime`（`-m full`）里，而 AR 论文运行默认 `-m base` 在 `sample/AR/ar.cxx`
直接调 `integrateOneStep`——守门从未触发；重跑结果与未启用完全相同，若直接下结论
就是“守门无效=机制不在近心点”的假归因（靠诊断计数才发现 0 次触发）。同日第二坑：
门控走廊用 r<rfac·q 时，在 rfactor(1−e)≳2（如 e=0.999+rfac=1e4）走廊覆盖**整条**
轨道，代价 4.8×；换成 e 无关的偏近点角相位门（cosE>cos dE）才正确。

**Root cause**: 同一积分器存在多条 per-step 驱动入口（`integrateToTime` 与 sample
工具 base/orbit 步循环），新增 per-step 逻辑只覆盖其一；“结果与未启用相同”有三种
解释（没触发/触发了但无效/被抵消），不做触发计数无法区分；半径类门控的走廊宽度
在 E 中为 2√(2R(1−e))，随 e 衰减发散，而注入区宽度在 E 中近似固定（~0.1–0.2 rad）。

**Prevention rule**: ① 给 AR 加**方法专用**的 per-step 机制时，**每条驱动入口**（`integrateToTime`
与 sample 工具 base/orbit 步循环）都要写同一个资格选择（构建宏 `#ifdef` + 武装 +
`g_func_on` + landing/截断），**默认分支永远是 `integrateOneStep`**，专用函数只在资格成立时
被进入——不要把它做成所有方法的必经包装函数（2026-12-15 作者纠正：本条首版写的“统一走
包装函数”把 `integrateOneStep` 整体包进了 `integrateOneStepEccAutoStep`，LogH/BLogH 也
要绕一圈，可读性反而更差）；② 首次
验证必须先证“真的触发”（编译期诊断计数如 AR_ECC_AUTO_STEP_DIAG，或要求结果随参数必
变），再下机制结论；③ 半径类门控（r<k·q）先算走廊宽度随 e 的标度，R(1−e)≳2 即
全轨道被门控——需要 e 无关门时用相位门（cosE>cos dE，走廊固定 2dE/2π）。

### 2026-12-24: 【休眠分支再启用前必须先重推导其守恒不变量】calcAccPert 的 flag=false 分支净内力残余摧毁正则化系

**Mistake**: §3.6 单极关断（`need_resolve_flag` 无条件 false）首次启用了 sample
`ARInteraction::calcAccPert` 里 2020 年起从未执行的 else 分支；7 种子重定标网格在
宽松边界（rc≥3e-7）灾难性失败（dE 1e-2~13、多处 dt_min abort、系统 c.m. 速度漂移
-0.056），而 rc=1e-7 只是轻度劣化。先排除了四个假设（pair 核不对称、成员槽陈旧、
KDTree 幽灵成员、校正器分支——全部代码核对排除）；单差二分（关断树 + 仅把该分支强
制为 flag-true 体，`if (true)`）一轮即恢复健康（4e-7），锁定分支本体。

**Root cause**: 两分支都在算"成员扰动减参考"，但参考不同。flag-true 减**成员质量
平均**：$\sum_i m_i(a_i-\bar a)\equiv 0$ 严格成立——内系统 c.m. 精确停在 AR 系原
点，正则化（Kepler 树）建立在该系上。else 减 **c.m. 点**扰动：残余净内力
$\ne 0$（四极量级），内 c.m. 随之漂移。分支归属由单差二分实验锁定（证据硬）；
漂移→正则化结构破坏→指数放大这一链条是从症状（内轨道 Ekin 振荡、步长坍塌、
system c.m. 速度漂移）推断的机制，未逐帧验证。分支自 2020 always-resolve 起从未
执行，不变量被违反五年无人知（与 PeTar lessons 2026-10-06 组 form/break
动量失配同族——同一个 $\sum m_i a_i=0$/表示切换守恒不变量，硬域内部
守恒不代表全局）。PeTar 的
`src/ar_interaction.hpp` 从来就是无条件成员平均（两实现不一致本身就是 bug 信号，
当时只当"对齐跟进项"记了）。**修复（2026-12-25 定稿）**：删除 else 分支，成员平均为唯一
路径。经过：首版（12-24）删分支 → 作者要求按 PeTar lessons 2026-10-06【结案】（潮汐
张量 T3，"两个分支都有同一泄漏"）的先例保留两分支、就地扣除均值 → 实现并验证后
确认扣除均值后两分支代数等价（$a_i-\overline{a}$），作者裁定回到单分支。恢复后的
源码重编译二进制与单分支网格二进制字节相同。

**Prevention rule**: ① 再启用休眠分支前，先用**精确代数**重推导它相对活跃分支的
守恒不变量（此处的净内力恒等式一算便知，成本为零）；② 二分实验设计成**单差翻转**
（只翻一个差异的变体），一轮健康结果即完成归因，胜过多轮假设-排除；③ 同一层的两
个实现（sample 与 PeTar）约定不一致时，先当 bug 信号查证，不要先记成"跟进项"；
④ 同类 bug 先查姊妹仓库的修复先例（这里是 PeTar【结案】的"就地加均值扣除"）确认
不变量；但修复若让两条分支在代数上重合，就合并成一条——保留两个等价分支会留下
休眠分支（标志恒定时另一支永不执行，正是本条 bug 的模式），也会让读者误以为存在
两种模式。先例可借鉴的是不变量（每个分支都要有 c.m. 扣除），不是分支数量。
（姊妹条：2026-11-06 触发证据——那条讲"证明改动到达执行路径"，本条讲"到达之后还要
证明路径本身没烂"。）

## Hermite Driver

Standalone-driver lessons: initialisation, checkpoints, block-step and time-step guards, palindrome/time-symmetry campaigns, run comparison methods. The group-criterion campaign lives in the next category.

### 2026-09-29: hermite 单机驱动 0 组初始化崩溃 + 输出时间分段重置——回文测试两坑

**Mistake**: 搭建组进出对称性回文测试时连环两个坑：(1) 输入组配置行写 `0`（无初始组）→ `COMM::List<int>::reserveMem(0)` 断言崩溃（`sample/Hermite/hermite.cxx` 对 `n_group_init==0` 无守卫）；(2) 前向日志末行 t=0.047 而积分到 T=0.29——一度误判运行提前中止；实际输出含**多段**，段边界处 `Time` 列重置（相邻行 dt 为负可作指纹），物理时间 = `Time + Time_offset`。

**Root cause**: 驱动器初始化假定至少一个组（sample 输入全带组）；输出分段由结构变化/重启逻辑触发，`Time` 是段内时间。另：`--print-width` 过小（20）时负数吃掉分隔符导致数值粘连不可解析（28 安全）。

**Prevention rule**: hermite 单机 IC 至少带一个组（`1 0 2 0 1` 格式：n_group、offsets、member 序号）；解析输出一律用 `Time+Time_offset`，并以负 dt 行识别段边界；快照解析用表头名→索引（`id<0` 滤除组 CM 块，`r_neighbor` 后列名 dt/SD 区分单粒子/成员）；`--print-width ≥ 28`。0 组守卫修复已在工作树（未提交）。

### 2026-09-29: 回文归因三明治——核心积分器时间对称、重启丢慢化状态、组事件是不对称之源

**Mistake**: 首轮回文测试（文件重启反转）测得 5–30% 回程差后一度归因于组判据不对称；分段重启对照显示**重启伪影本身（0.17–0.42）比回程差（0.05–0.10）大 2–6×**——文件重启只保留 (m,x,v)，慢化状态/步长表全部重导。

**Root cause**: 分层归因（新工具 `hermite --reverse-at`，输出边界内存内速度反转，零重启）：(a) **纯双星（零组事件）回程 5.7e-12 / 7.5e-8**——Hermite+AR+slowdown 核心近机器时间对称；(b) 任何含组进出的三体构型回程速度误差 30–50%（差 6–8 个量级），且事件序列非镜像（f/b=2/0、4/1、18/1）；(c) 误差幅度受混沌放大调制，与事件数无单调关系（rg=0.012 事件最少误差最大）。形成（距离判据）与释放（r_break+轨道根数）判据不配对是结构性的。

**Prevention rule**: 测时间对称性必须用内存内反转（--reverse-at），文件重启反转混入慢化状态丢失；对称化改进的靶点是组进出判据（单阈值状态函数 + 力平滑混合），核心积分器与重启机制是两个独立问题（后者值得单独修：checkpoint 补慢化状态）。

### 2026-09-30: 对称判据落地受阻于更深层——嵌套 slowdown 树自身不时间反演（回文分层测量的新发现）

**Mistake**: P2 对称判据（`--group-symmetric`：形成去 drdv<0 方向门、释放纯状态函数 r>R&&apo>R）实现后回文验收仍无改善（dpos 与 legacy 逐位相同），一度以为判据无效果；全组构型（rg=0.1，无单粒子无组事件）测试揭示真因。

**Root cause**: 分层回文测量：(a) 单层慢化双星（κ=32）回程 5.7e-12 ✓；(b) **嵌套慢化树三体（内对+外轨双层）全组无事件回程 mirror=9.6e-5、dvel_rt=1.3**——慢化树的内部状态（更新调度/子轨道相位）在速度反转后不对齐，位置近似回而内轨相位错（dvel 放大）；(c) 判据层在此之下被掩盖。另：驱动级 jerk（force_ 数组 acc1）在下次块更新前不被预测使用——翻转与否无差（假设被数据否定）。对称判据本身已生效（同轨迹事件 2→29，apo>R 对每近心一对进出）但当前过抖，需 β 平滑窗。

**Prevention rule**: 回文归因必须逐层：纯双星→全组多体→混合单粒子+组，每层一个反转语义问题。嵌套慢化反演语义（syncTreeSlowDownAndDs 调度的奇分量/慢相位重启）是判据对称化之前的先决修复。`reverseVelocities()`（vel+force.acc1+vcm_record+pred 副本）已加入 HermiteIntegrator 作为标准反转原语。

### 2026-09-30: 修正前条归因——组"事件注入"确证；判据对称(何时)≠过渡对称(如何)；回文注入地板 ~dt_max²

**Mistake**: 前条把全组三体回文缺口归因"嵌套 slowdown 树不可逆"——被数据否定：该构型与弱扰动 IC 的 κ 全程=1（`--slowdown-ref 1e-30` 与默认逐位相同，慢化从未激活）。真正因果链由同 IC 三配置对照闭合。

**Root cause**: (1) **回文注入地板**：反转点一次性局部误差（tsyn 着陆/子步非自伴），随 dt_max **平方**衰减（0.25→1e-2；0.0039→6e-6）——回文验收必须用细块；(2) **组事件注入**：同弱相遇动力学下，无事件=地板 5.6e-6，2 次事件=1.5e-3（270×）——每次组进出注入 O(1e-3) 不可逆误差，与判据模式无关（对称判据 7-11 次事件同幅度）；(3) 判据对称（事件**何时**触发已镜像）不充分——**过渡对称**（事件**如何**改写积分器状态）才是注入源：merge（addGroups：vcm_record/ds/epert 从新树重导）与 break（breakGroups）两条初始化路径不对称，AR 子步相位在树重构时重置。混沌放大只在地板×弱增长下起次要作用（无事件对照排除主因）。

**Prevention rule**: 回文验收配置=弱扰动 IC + κ=1 + dt-max-power 8（地板 6e-6）；判据层与过渡层分开验收：前者看事件时间镜像（对称判据已达成），后者需统一 merge/break 的状态重导路径（同一 state→state 函数，方向无关）——这是下一个实现目标。归因结论必须配 κ 与 SD_factor 列的实测（两次"slowdown 假设"都被 κ=1 否定）。

### 2026-10-01: 统一判据的 κ 分支在 break 侧是死代码——守卫条件与短路首分支矛盾；κ 估计约定两边不一致

**Mistake**: 统一判据重构后声称 "form=P / break=¬P 构造性互补"，但 break 侧保留了守卫 `(bin_root.r > r_break_crit) && n_member==2` 才算 κ，而 `groupedCriterion` 首分支 `d > r_crit → false` 直接短路——κ 只在 d>r_crit 时被计算，恰是它永不被咨询的区域；d≤r_crit 时 κ 取默认 1e-2（≥阈值自动通过）。break 实际退化为纯 `d > r_crit`，在宽 apo 区与 formation 不互补。同时 κ 估计约定两边不同：formation 喂力单位质量加权场（含内部互势项），break 喂 CM 比场；formation 的 κ_ref 带质量比缩放，break 用组内存储值（初始化时不带缩放，`symplectic_integrator.h:1874`）——`force²/pot` 不守恒于该缩放，1e-2 阈值两边含义不同（差 ~m_cm 倍）。

**Root cause**: 把 "κ 只在需要时才算" 的优化写成与谓词短路结构冲突的守卫；两处调用点各自内联 κ 配方导致约定漂移无编译期/测试期可见性（样本单位 G=1、m~1 下因子≈1，数值上不可见，PeTar 单位下 1-2 个量级）。用户质疑"判据真的对称吗"触发审计才发现。

**Prevention rule**: 统一谓词必须**吞掉**其全部输入的计算（估计器内聚进 `groupedCriterion`），调用点只传原始态量并统一到单一物理约定（这里是 CM 比场、external-only）；"互补性" 声明前必须逐分支核对可达性（守卫 × 短路路径），不能只看公式形态。验证：定向 IC（宽 apo e=0.9 双星 + m=20 掠过）触发二体 κ-break（d≪r_crit、κ≈4e-3）；回文不劣化（事件计数 3/1→4/3）。

### 2026-10-03: hermite 单机 checkpoint 用活跃组数直接索引组槽位——mask 复用后写错组并 abort

**Mistake**: `writeCheckpoint`（hermite.cxx）以 `getNGroup()`（活跃组数）为界直接索引 `groups[i]`；组槽位经 break→mask→复用后，前 n_g 个槽常是已 clear 的空槽：`members.reserveMem(0)` 断言 abort（Plummer N=20、rg=0.05，t≈246 首触发），即使不 abort 也写出错误的组配置（重启即静默错）。长事件 bench 被该 bug 阻断，一度疑为新插桩所致（plain 二进制同参复跑排除）。

**Root cause**: 活跃组身份在 `index_dt_sorted_group_`（排序索引表），`groups` 是含 mask 槽的存储数组——两个"第 i 个"含义不同；类无访问器，调用点自行猜测索引约定。

**Prevention rule**: `HermiteIntegrator::getGroupIndexSorted(i)` 已加；任何遍历活跃组的输出/后处理必须经它取槽位，禁止 `groups[i]`（i<getNGroup()）。诊断归属未知崩溃时先用未改动的二进制同参复跑（本次 40 s 排除插桩嫌疑）。

### 2026-10-03: 回文对照三坑——对比对象是初始态、slowdown-timescale-max 默认耦合 time-end、事件日志须用物理时间

**Mistake**: Phase-1 回文首轮全部 O(1) 无效：(1) pal(2T) 与 ref(T) 的 checkpoint 对比——正确对象是**初始态的镜像**；(2) ref(-t T) 与 pal(-t 2T) 未显式钉住 `--slowdown-timescale-max`（默认=time-end，两跑动力学不同）；(3) GEID 事件日志打 `time_`（内部时钟，shiftTimeOrigin 重锚后周期回绕）→"事件集中在初始相"误读 → 窗口选错；另 N=20 窗口 >数个时间单位即混沌饱和。

**Root cause**: 回文数学对象是 state(2T)≅镜像 state(0)，中间任何状态都不可作参照；time-end 身兼积分终点与 slowdown 上限默认两个语义；time_≠getTime()（物理=内部+offset）。

**Prevention rule**: 回文对照= pal(2T) checkpoint vs 质心平移后的 IC（`pal_vs_init.py` 模式，H4Particle 记录 184 B：Particle 112 + dt/time/acc0/acc1/pot 72）；成对跑必须显式同传 `--slowdown-timescale-max`；诊断日志一律打 `getTime()`；窗口选在事件簇后最近输出格点且总长 ≲2 时间单位。基准数：安静地板 5.1e-6（dt-max-power 8，与 2026-09-30 的 5.6e-6 一致）；+1 对 chatter 事件 5.3e-5（10×）；同相遇 Hermite-only（rg=1e-7）O(1)——混合方案比纯单粒子路径可逆性好 4 个量级。

### 2026-10-03: 切换位置主导缝合成本——早切换在孤立相遇好 400×、强扰动场仅 ~3×（回文 r-group 扫描）

**Mistake**: 归因链条上把"切换固有截断"当作不可调的常数残差收尾；用户质疑"是否切换时机不对"触发参数扫描，发现切换位置才是主导杠杆。

**Root cause**: 专用三体回文 IC（0.45+0.45 双曲相遇 peri=0.02 e=1.067 + 伴星）扫 `--r-group`：0.05（近心才切，55-60 AR 子步）dvel 3.0e-4；0.4（早切，460 子步，整个强场段含近心点由 AR 一体积分，两次切换都在 dr≈0.44 平滑场区，且反转点落在组存活期内不再触发新切换）dvel **7.5e-7**（400×）。伴星拉近加重扰动（pert 比进入生产量级）后：0.05→6.9e-4，0.4→2.4e-4，优势缩到 **3×**——AR 组内存活越长，冻结扰动误差累积越多，吃掉缝合节省。

**Prevention rule**: 组进出的误差评估必须报切换半径，不能只当固定残差；最优 r_group 是扰动场的函数（孤立系统宜大、密集场收益有限且伴随更多组/更长寿命/性能代价）。生产侧验证**不能**用回放：判据半径烧录在 dump 的逐粒子 changeover 态，data.par.hard 的 r-group 修改无效（实测 0.1–10× 因子下 r_crit 逐位相同，x30 触发 r_search 断言）——须用改参的目标生产运行段（或 dump 补丁），也别用孤立 IC 外推。另：r-group 经 r_neighbor→`calcAcc0OffsetSq` 间接影响块步控制器，"无组"对照在不同 r-group 下不是同一条轨迹。

### 2026-10-03: 【切换层注入归因三律】一次性记账看净值不看单项、审计表会过期、对照组必须同相遇——切换层终判"是解的一部分",成组门优化方向已死

**Mistake**: 切换层统一调查(Phase 1/2,2026-10-03 关闭)中途的三次归因偏差:① Phase-1 bench 报"每 break 3e-2 注入"并据此锁定 #4/#5 为待修项;② 审计表(§3)把 #4 kappa 采样调度、#7 重入初始化分裂列为待修不对称;③ pre-consolidation 时期的"无事件 5.6e-6 vs 2 事件 1.5e-3(270× 劣化)"测量被当作切换层有害的证据。

**Root cause**: ① FORM 时 AR 记 `de_sd=+E_bin(1-1/κ)`、BREAK 时 Hermite 记 `-E_bin(1-1/κ)`——**逐对相消**,单事件单项是定义性缩放项,每周期净注入 ~1e-3·E_bin 才是预算量;② 审计表描述的是 pre-consolidation 行为,#4 的"formation 锚定调度"(`time_update_`/`setUpdateTime`)在 HEAD 已是死代码,#7 重入路径已统一为 `initialIntegration` 同款;③ 270× 来自未配对对照——正确对象是**同一条相遇轨迹**的分组 vs 不分组(matched-control:分组 3.0e-4 vs 纯 Hermite 9.5e-3,**好 32×**)。

**Prevention rule**: ① 注入/误差预算先验证记账项是否成对相消,报净值;② 按审计表设计修复前,先在 HEAD 上确认审计项仍存在(grep 调用点/测死代码);③ 跨方案误差比较必须 matched-control(同 IC 同相遇,仅切换 r-group 门),非配对的历史测量不可复用;④ 附带裁定:fixed-ds(`-e 1e10`)与自适应位相同→自适应 ds 控制器(#6)对 chatter 类无贡献;"值不值得成组"门方向已死(单扰动源 68×..1.1e8×、12 伴星环 6.4×..7000× 分组全胜,无有害阈值);kappa gate 与 kappa_ref 约定强耦合(sample 默认 1e-6 在潮汐环境完全拒绝成组,生产用 1e-4);判据/切换工作的回归工具是 `sample/test/group_transition_bench.sh`(8 案例+`--scan` 杠杆方向门)。

### 2026-10-13: 【退化分支门控】crossing dt 界限只应在准则退化(零加速度/零 jerk)时介入——无条件 cap 干扰 Aarseth 准则,且门控版顺带修复 T1 最粗端点悬崖

**Mistake**: per-slot crossing 界限(459e-461e)在所有调用点无条件 `min()` 进 dt_limit,对一切有速度的粒子生效;用户指出这干扰了原算法——有真实力时 Aarseth 准则本身随加权力的增长自适应收缩,几何 cap 冗余且在弱力非零区产生不必要的过小步长。5765150 提交信息自证其职责本就是"force-free particle"场景(旧 HERMITE_MONOPOLE_DT_LIMIT 的替代)。

**Fix**: 把界限移入 calcBlockDt2nd/4th 内部:仅当 `s0==acc0_offset_sq || s1==0.0`(准则无力度尺度)时,dt_ref 用 `max(eta_4th·r_limit/|v|, dt_min)` 替代 NUMERIC_FLOAT_MAX;调用点恢复原算法签名(vel/r_limit 作模板参数传入,兼容 PS::F64vec)。力驱动的 sub-dt_min 需求仍按策略 abort。验证:note 复现器干净(−3e-12);T3 10/10 计数器逐位不变;T1 si00 与旧版逐位相同;**T1 crossfull_r015_si07(最粗 dt 端点,458e-461e 在 LWLaptop 全崩)两族均确定性通过**——机制:粗 dt 交界后的伪轨道在关键步出现精确零加权力,458e 无限制→dt_max 跳步落上碰撞航线,门控版以 eta·r_in/|v| 尺度解析接近段。

**Prevention rule**: ① 几何类 dt 界限只应填补充准则失效的退化分支,不得无条件叠加——先问"准则在该状态有没有力度尺度";② 安装二进制按 configure 族覆盖:一次 `make install` 只装当前族,跨族验证前必须逐族重装(本次 T1 non64b 首轮用了旧安装件假失败);③ 端点悬崖的 FP 敏感结论要保留"策略改动可移动悬崖位置"的开放性——语义修复需单变量对照(同机同编译器只改源码)确认。
## Group Switching Criterion

The tidal-strength group-switch campaign (from 2026-12-17): criterion design and jurisdiction, calibration regimes, cluster ICs and test benches, diagnostics cleanup, representation-choice findings (reference: docs/h4-group-switch-criterion_notes.md; the plan is retired, its history is in git).

### 2026-12-17: 【组切换 v1：索引口径与“同值预测态”测试盲区】新辅助函数把 group 伴侣的索引二次加 offset——单元测试全绿，驱动 force-split 冒烟才 abort；逐次评估的 trace 刷 3.8e6 行

**Mistake**: 为“同一时刻状态”新增的 `groupSwitchPartnerState`（`src/Hermite/hermite_integrator.h`）对 group 伴侣取 `pred_[_j+index_offset_group_]`，而调用方传入的 `_j` 对 group 已是 `slot+offset`——伴侣是“本块未步进”的 group 时 `List<Particle>::operator[]` 越界 abort。单元测试 93/93 全过：用例里的 group 伴侣都是本块刚步进（走存储态分支）；“未步进伴侣”用例只把 `cm.time` 拨回，改不了私有的 `pred_`，预测态与存储态逐位相同——只证明了分支被走到。第二坑：对每个分层决定打 `GS:` trace，而被否决的候选在每个块步都被重评——force-split 冒烟 120 s 打出 3.8e6 行并超时，一度被误读为“split 表示下运行极慢”。

**Root cause**: Hermite 层有两套索引（single 原索引 / group `slot+offset`），新函数把“判断是 single 还是 group 的口径”与“取数据的口径”混用；测试只覆盖了便宜的状态（伴侣刚步进）；trace 按“评估”而非“状态变化”设计。

**Prevention rule**: ① 新增按索引取状态的辅助函数，测试矩阵必须覆盖 {single, group} 伴侣 × {本块已步进, 未步进} 四格，且未步进的一格要让 `pred_` 与存储态**不同**（走一步积分或给测试钩子）——“预测态=存储态”的测试只证明分支被走到；② 委托长 campaign 前先跑一次带强制覆盖（force split / force merge）的驱动冒烟，出错用 `gdb -batch -ex run -ex bt`（本次 2 条命令定位，比回传子代理再往返快一个量级）；③ 诊断 trace 只打状态变化（形成/拆开），对每步重评的否决做边沿触发或按外轨周期限频；④ force-split 把紧致三体（外轨近心点仅 ~3× 内双星远点距）强行拆开会让 split 表示病态（2e6 行 `Large_energy_error`）——这是判据应当合并的证据，不是运行故障。

### 2026-12-17: 【hermite 回归 campaign 的环境坑】ustabquin 输入缺尾组行、sidecar 写在输入旁、`make install` 被 mpfrc 阻塞、PeTar 构建目录在仓库根

**Mistake**: 委托子代理做 mode-0 逐位回归时连环四个环境坑，各耗一轮往返：(1) `~/localdata/SDAR_BLogH/ustabquin` 无尾随组配置行，新旧二进制都在 `readGroupConfigureAscii` 断言 abort；(2) Hermite 把 `.par/.meta/.last` 写在**输入路径旁**，直接跑 `sample/input/triple.stable.lowm3` 会污染 `sample/input`；(3) `make -C sample/Hermite install` 依赖全部目标，被存量 `hermite.mpfrc` 构建失败阻塞，装不了；(4) `make -C PeTar/build` 无 Makefile（配置过的 Makefile 在 PeTar 根）。

**Root cause**: 单机驱动的输入约定（必须带组行，即使是 `0`）只记在 2026-09-29 条目里，存量数据文件未按此修；sidecar 文件名取自输入路径；install 目标与 mpfrc 目标捆绑；PeTar 的 `build/` 只放产物。

**Prevention rule**: ① 回归用例一律跑**输入的 scratch 拷贝**（缺尾行就补 `0`），不直接跑 `sample/input` 与 `~/localdata` 的原件；② 需要安装时按单目标装（`install -m 755 build/hermite build/hermite.btlogh ~/bin/`），或先修 mpfrc；③ PeTar 编译检查用 `make -C /home/lwang/code/PeTar -j8`（仓库根），`build/` 不是构建目录；④ 子代理 brief 里预先写明这三条，省一轮往返。

### 2026-12-17: 【bench 工具只验证了“我用过的路径”】空过滤器下管道上游 EPIPE、chatter 用例前提从未成立、计时 run 的 stderr 走管道吃掉 30% sy、崩溃证据随目录被删

**Mistake**: (1) `sample/test/group_switch_bench.sh` 的 case 过滤写成 `{ [ -z "$FILTER" ] || grep ...; } > jobs.tsv`，只用带 `--filter` 的 pilot 验证过；正式发起时空过滤分支不读 stdin，`set -o pipefail` 下上游 python/awk 收到 EPIPE，脚本在 `nohup` 之前中止（子代理的发起检查发现）。(2) ts6a/ts6c 两个 chatter 用例（设计前提：近心点在 r_crit 内、远心点在外 → 每条外轨两次跃迁）取 `q = q_from_r(9e-6)` = 0.09 ≫ r_crit = 2.4e-3，全程 0 次 form/break，分析表照常输出 "0 / 0" 而无告警；另一处心算周期把 a³ 算错 3 个量级，步数与耗时预估全错。(3) 星团计时变体的 stderr 经管道交给 awk 过滤 `Large_energy_error`：每个 run 多一个吃 CPU 的 awk，`top` 的 sy 占 ~30%，load 45 > 32 核——墙钟比（m1/m0）被管道开销污染，只能杀掉重启。(4) 第一次星团 launch 里 seed 3 的两个 mode-0 run 以 exit 134 结束（`Error! adaptive ds below time resolution in integrateToTime: ds=1.8485e-17 dt(one step)=1.68147e-18 dt_step_floor=2.55465e-18 gt_drift_inv=10.9934 time=0.00287078 ... step_count=1292`，`Large_energy_error_total` 1.7e6）。我把报错里的 `time=0.00287` 当成物理时间，于是：重启 campaign 前删掉了这两个 run 目录；随后用 `-t 0.005` 与 300 s 超时重跑 14 次“全部正常”，一度写成“不可复现、原因未明”。实际该时间是周期性时间原点平移后的**内部时钟**（物理时间 = `Time + Time_offset`，报错发生在 t=4 的输出之后，物理时间 ≈ 4.0029），重跑根本没跑到那里；重启后的 campaign 在同一物理时刻、同一数值逐位复现（mode 0 的 plain 与 audit、mode 1 皆崩），触发态是 4 粒子组里一条 e = 0.999995 的轨道近心点穿越——属于用户未决的 `adaptive ds` bug。(5) 想用 t=4 的 checkpoint 快速复现时凭记忆写成 `-c <ckpt>`：`-c` 只是 checkpoint **文件名**，结果从 t=0 起跑了一个全新 run（6 分钟、0.5 GB stderr 后才发现行时间不对）；正确写法是 `-l` 且 checkpoint 作为位置参数。而该 checkpoint 重启后在 `HERMITE_DEBUG` 断言 `sortDtAndSelectActParticle`（driver 在 `initialIntegration()` 排序之后才恢复保存的 `dt`；HEAD 二进制相同，既有的重启路径问题），所以复现手段只剩从 IC 完整重跑（约 11 min）。(6) isolated（10 worker）与星团（32 run）两个 campaign 并发，load ≈ 47 > 32 核：配对墙钟比仍可比较，但绝对墙钟被高估。(7) 给运行中的 campaign 换 launcher（`jobs.sh` 改为原子认领 + 等待进行中的 run）时只 kill 了 `bash jobs.sh`，子进程 `xargs` 继续用旧版 `run_one`（`mkdir -p`，不认领）派发；新版等待循环里的 `$CLAIM_WAIT` 也没有随 `export -f run_one` 进入子 shell（非导出变量为空，`[ 0 -lt ]` 直接为假），“等待进行中的 run” 实际是“立即接管”。两套 launcher 各起一个进程写同一个 `out.log`，7 个 run 的输出交错，靠 `claims.log` 与 `exit 143` 才定位并删除重跑；手工测试是在同一 shell 的子 shell 里调用 `run_one`（变量可见），没有暴露问题。(8) `sample/Hermite/Makefile` 默认定义 `AR_COLLECT_DS_MODIFY_INFO`：每条 AR 步长控制器告警经 `std::cerr`（unitbuf，逐 `<<` flush）打出，N = 500 星团一个 run 5.6e7 行；seed 1 前 2 个时间单位 85 万行、占墙钟 1/3（去掉该旗标重建后 270 s → 179 s，表格逐位相同）。audit 变体的 stderr 又走管道交给 awk：步数与 plain 逐列相同，`prof_AR` 却 4785 s → 10259 s（2–5×，写端被过滤端阻塞），14 个 run 跑 3.5 h 还剩一半以上；我先把“audit 慢”猜成 `calcEnergySlowDown`，看了 `prof_adjust`（337 s 对 268 s）才排除。(9) 停星团 campaign 时用 `pkill -f 'hermite.btlogh -t 100'`：k1d 的 ts4g 命令行恰是 `-t 2600.76` 才幸免——按命令行片段匹配会误伤任何 `-t 100.x` 的其他 campaign。(10) bench 的 `--filter` 作用于“名称<TAB>命令”整行，带 `$` 锚点的名称正则匹配 0 行，`set -e` 下脚本在 grep 处静默退出，只剩空的 `jobs.tsv`。

**Root cause**: 工具按“我用过的方式”验证，默认路径（空过滤）与设计路径（计时 run 不应有 stderr 管道）从未各跑一次；分析脚本对“测试前提不成立”（跃迁 0 次、事件数 0）没有显式告警；失败 run 的目录被当成普通临时文件清理。另一个顺手踩到的口径坑：`N_SD` 是 AR 积分器个数（一个双星与一个合并三体都是 1），不能当“组数”用于判定 split/merge。

**Prevention rule**: ① runner 的每条代码路径（空过滤 / 有过滤 / `--plan-only` / 真跑 / 各 suite）发起前各验证一次；过滤段必须无条件消费 stdin（先落 `jobs.all.tsv` 再 `grep` 或 `mv`）。② 每个用例在 `case.json` 里写可执行的前提（如最少跃迁数），分析脚本逐用例断言并打 `PREMISE FAIL`；pilot 覆盖每个用例族至少 1 例并核对事件数。③ 周期、步数、耗时一律用代码算（`period()`），不在脑内做 a³。④ 计时 run 的 stderr 直接丢弃或写文件，不过管道；发起后看 `top` 的 us/sy 与忙进程清单（`ps -eo pcpu,comm --sort=-pcpu`）。⑤ 清理 campaign 目录前先归档所有 `exit != 0` 的 run 目录（整目录打包）——`adaptive ds` 崩溃属于用户的未决 bug，复现日志本身就是证据。⑥ 判定表示用“≥3 成员组的 formation 事件数”，不用 `N_SD`。⑦ 读 abort 报错里的时间先对照 `out.log` 最后一行的物理时间（`Time + Time_offset`）：报错打印的是原点平移后的内部时钟；“短跑不复现”不构成证据，除非短跑越过了报错的物理时刻。⑧ 重启/续跑命令先看 `-h`（本 driver：`-l` + checkpoint 作为位置参数；`-c` 仅命名 checkpoint），发起后核对第一行输出的物理时间与 `Time_offset`。⑨ 发起多个 campaign 前把并发进程数加总（worker 数 + run 数）≤ 物理核数，否则计时类 run 的绝对墙钟不可用，只能报配对比。⑩ `export -f` 导出的函数在子 shell 里只能看到导出的变量：函数依赖的变量一律 `export`，并在函数内写成 `${VAR:-默认}`。⑪ 替换 launcher 时核对进程树（`ps -eo pid,ppid,args | grep '[x]args'`），`jobs.sh` 与其 `xargs` 一并结束；等待/认领分支要用一个真实在跑的 run 加第二个 launcher 来验证（出现 `sleep` 等待进程，同一目录只有一个 hermite），手工造的“进行中目录”不算。⑫ 分析脚本带输出完整性检查（记录时间严格单调且等间隔；两个进程交错写入表现为重复/倒退的时间或残行）。⑬ 计时 run 用不带 `AR_COLLECT_DS_MODIFY_INFO` 的构建（`hermite.btlogh.quiet`：`sample/Hermite/Makefile` 的旗标去掉这一个 `-D`；PeTar 构建本来就不带它），同一组 m0/m1 配对必须同一构建；audit 的 stderr 写文件、跑完再过滤；对比 plain 与 audit 的步数列（应相同）和 `prof_AR`，差出倍数就是 I/O 而不是测量开销。⑭ 结束 campaign 一律按 PID：从 `/proc/<pid>/cwd` 取运行目录筛选后再 kill（`for p in $(pgrep -x hermite.btlogh); do readlink /proc/$p/cwd; done`），不用命令行片段匹配。⑮ 对 Tab 分隔行过滤不要用 `$` 锚点（名称后是 `<TAB>`），用 `[[:space:]]` 收尾；发起后核对 `jobs.tsv` 行数与 “launched” 行。⑯ 队列的 order 文件必须是**整行**（name<TAB>input<TAB>cmd：`awk -F'\t' '/…/ {print}'`），`run_one` 拿的是整行；只写 name 的 order 让每个 run 在 1 秒内 `cp: cannot stat ''` 后以 `done` 结束（ts7v3 第一次发射，10 个 run）——发起后 1 分钟核对首个 run 目录（有 `input.dat`、`out.log` 在增长）。临时 watcher / 队列脚本把 workdir 写成参数，不把路径硬编码在脚本里（v2 的 watcher 差点对 v3 的目录空转）。

### 2026-12-17: 【孤立多体组被整体时间膨胀——根节点 slowdown 因子 = t_end/P_out】merge 表示只走了 1 条外轨、KL 周期消失，而能量误差看起来“与论文一致”

**Mistake**: (1) 孤立 suite 的 merge / auto / legacy 表示在 Hermite driver 里默认带根节点 slowdown：`SlowDown::calcSlowDownFactor` 在 `pert_out == 0` 时取 κ = timescale_max/P（与 `--slowdown-ref` 无关），driver 默认 `timescale_max = time-end`，于是 κ_root = t_end/P_out（十轨测试 = 10，KL 四体 155，slowdown 测试系统 3725）。嵌套 slowdown 把整个组（内轨 + 外轨）同比例放慢：merge 实际只经历约 1 条外轨，split（两个双星组，κ = 1）走满 10 条。ts2/ts3 的 ε_merge 与论文只差 ≤ 1.5×（κ=10 的 1 条轨道对 κ=1 的 10 条轨道：9.9e-11 对 1.5e-10、3.9e-9 对 4.6e-9），被当成“配置正确”的证据；直到 KL 四体群的内轨偏心率全程恒为 0.900000（稠密输出：0.008 时间单位内 0 次近心点通过）才暴露。(2) 同一源码、同一 IC：AR driver 的根 κ = 1（`applyStableCheckAndSlowDown` 走 apo ≥ r_break_crit 分支），Hermite driver 为 155——两个 driver 的“κ=1”不是一回事。(3) e-auto-step 的证据原本取自 `auto_eas`，而两个 KL 型用例 auto 都判 split，`auto_eas ≡ split`，等于没测。

**Root cause**: 以为 `--slowdown-ref 1e-60` 就关闭了全部 slowdown，不知道 `pert_out == 0` 分支绕过 κ_ref；只用能量误差对照论文（对时间跨度不敏感），没有轨迹级检查（外轨近心点通过数、内轨偏心率演化）。

**Prevention rule**: ① 孤立多体组一律显式 `--slowdown-timescale-max ≤ P_out`（`group_switch_ic.py` 已为每个用例写入 P_out/2：根因子 1，内层 slowdown 上限 P_out/(2 P_in)）；跨 driver 对比前先核对 `Group formation` 行的 `SD:` 字段。② 表示的正确性看轨迹而不只看误差：十轨测试的外轨近心点通过数应 ≈ 10，KL 系统的内轨 e 必须演化。③ e-auto-step 类“只在合并表示下生效”的选项，测试用例要用强制 merge 的变体（`merge_eas`）。④ 附带发现（待作者判断）：同一 KL 四体群在 κ_root = 1 时，Hermite driver 的 BTLogH 初始步长 0.37，AR driver（HEAD 同源码构建）为 0.0186；Hermite 侧 `-e 1e-4` 下每步都被能量控制器折半（61 万条 `Large_energy_error`）并最终出现 14–47% 的能量误差，`-e 1e-6` 下在 e → 0.99999 的近心点处以 `adaptive ds below time resolution`（gt_drift_inv ~ 1e11）abort——与星团 seed 3 的崩溃同族；复现：`/tmp/gs_klcheck/kl1g.dat`，`hermite.btlogh --g-func 1 --slowdown-timescale-max 0.35 -e 1e-6 ...`。

### 2026-12-17: 【论文阈值表在目标 driver 里失准——S–B 边界随 N_s 与外轨偏心率移动、B–B 边界随 N_s 与 e_o 移动，必须在同一 driver 的网格上重新标定】

**Mistake**: 把 BTLogH 论文 §4.4 的 S–B 边界 3e-7（N_s 无关、圆外轨）直接写进 Hermite driver 的表 v1。Hermite-driver 网格随后显示：(1) N_s = 64 / 128 时合并与拆分表示的交叉在 (9e-7, 2.7e-6)，比论文高一个网格——v1 在 9e-7 格判 merge，而 split 准 4–8×（64：4.8e-10 对 1.1e-10；128：9.4e-10 对 1.1e-10）；(2) 外轨 e_o ≥ 0.2 时合并三体带有近心点穿越造成的误差地板（N_s 32：2e-8 … 1.1e-7），交叉移到 (9e-6, 2.7e-5)，是圆轨的 ×50（ts4c，R = 9e-6、e_o 0.3–0.9：split 好 4–12×），N_s 64 / 128 为 ×3；e_o 在 0 与 0.2 之间没有测点。论文自己的 e_o 扫描（AR driver，S32）已提示“约一个量级”，但 v1 把 e_o 因子留成默认关闭的可选项——偏心外轨与 N_s ≥ 64 两类情形都把更差的表示判成 merge。(3) v1.1 只修了 S–B，B–B 仍照抄论文（1.6e-3 / 1.6e-5 / 5e-6）：N_s = 64 的单次实现网格非单调（2.7e-4 格 split 好 11×、9e-4 格 merge 好），按“交叉在 (9e-6, 2.7e-5)”读数；三个实现的重复网格（ts3r）给出 (2.7e-5, 9e-5)，即 S64 条目应为 4.9e-5（比论文高一格），而单次实现里 e_o 扫描在 N_s 64 给出一致的 4.9e-4（×10）。(4) B–B 的 e_o 因子同样没测：e_o = 0.2 交叉不变，e_o ≥ 0.3 移到 (9e-3, 2.7e-2)（×10，N_s 32），N_s 128 为 ×3.1——v1.1 在偏心 B–B 上把 split 好 5–20× 的格判成 merge。

**Root cause**: 把“论文数值”当成 driver 无关的常数。论文扫描用 AR driver（Yoshida-6、η₄、无 Hermite 块步），Hermite driver 里合并组在每个 c.m. 块步着陆；边界是 ε_BT 与 ε_H4 两条曲线的交点，任一条随 N_s 或 e_o 改变斜率，交点就移动。

**Prevention rule**: ① 阈值表只在与部署目标相同的 driver / 配置网格上标定（每个 N_s 一行，圆轨与偏心轨各一列，**每种类型各一套**），论文值只当先验；② 接入前至少各跑一组 N_s 与 e_o 的对照网格，交叉位置与先验差 ≥ 1 格就重标；③ 表的每个维度（N_s、e_o）都要有 driver 选项与单元测试断言（v1.2：`--group-switch-rc-sb32/64/128`、`-rc-bb32/64/128`、`-eo-g32/64/128`、`-eo-g-bb32/64/128`）；④ 没测到的区间（S–B 的 e_o ∈ (0, 0.2)、B–B 的 e_o ∈ (0.2, 0.3)、高阶类型的 e_o 因子）写成 open item，不用插值假装覆盖；⑤ 交叉附近 1–2 格内比值随实现跳变（B–B S64：2.7e-4 格 11×，重复网格里 4/4 个实现反向）：边界格的每个 R 值至少 3 个实现（轨道相位 / 内轨 e 不同），条目取重复网格的交叉；一次实现的网格只用来定位范围。

### 2026-12-17: 【星团测试 IC 的候选必须落在边界两侧——先看普查再发射】两版 IC 都把 gate 要检验的那一侧做空了

**Mistake**: (1) 星团基准 IC v1（层级占双星的 2%，a_in 3e-5 … 1e-4，f = q_o/r_apo,in = 2.5 … 60，e_o ∈ [0, 0.5]）：按判据口径算 R = (M_other/M_k)(r_apo,in/r_peri,o)³ = 0.5 f⁻³ ≥ 0.5 × 60⁻³ = 2.3e-4，而 S–B 的边界是 3e-7（偏心 1.5e-5）——**所有** S–B 候选都在 merge 侧，gate 一次也不会否决，v1 campaign 跑了 19 个 run 才发现“0 个 SB 候选被翻转”。(2) v2 改成“候选按构造落在边界附近”（f 绕边界取），但 B–B 的第二颗内双星取成“最紧 10× 更紧”：R_min 取的是**最紧**那颗双星上的潮汐（r_apo,k 小 → R_k 小），于是 43 个 B–B 候选里 40 个落在 split 侧——发射 6 分钟后看普查才发现，杀掉重发。两版都是先发射、后看普查。

**Root cause**: IC 的参数范围按“物理上像星团”（a_in、f 的宽对数分布）取，没有按“检验判据”取：判据只在边界两侧各 1–2 格内才可能选错，范围再宽也只是把候选推到某一侧的远处。R_min 的 min 是对**每颗内双星各自的** r_apo,k 取的——第二颗双星越紧，R_min 越小，与“哪颗双星决定 f”无关。

**Prevention rule**: ① 基准 IC 生成器必须输出普查（每类型：候选数、hierarchical 数、按当前表预期的 merge / split 数，`expect` 字段），发射前打印并要求每种类型两侧都 ≥ 3 个；② 候选按构造落在边界两侧：先从表中读边界 R_c(type, e_o)，反解 f = (0.5/R_c)^(1/3)（S–B）或 f = (R_c)^(1/3)ρ（B–B，ρ = r_apo,2/r_apo,1 ∈ [0.7, 1]），再在对数轴上取 ±0.17 dex；多颗内双星时取**可比宽度**（同一 e、0.7–1 倍），不要让其中一颗主导 R_min；③ 生成器每改一次就重算普查（`python3 - <<EOF` 读 JSON 的 `expect`），不要凭估计（v2 的估计“37% merge”没算 e_in 独立抽取把 r_apo 比值拉到 0.3 的影响，实际 7%）；④ 发射后第一分钟核对：某个 run 目录里应有 `input.dat` 且 `out.log` 在增长——name-only 的 order 行会让 run 在 1 秒内以 `done` 结束（见 bench 工具条 (11)）。

### 2026-12-17: 【长 Hermite 块下合并 BTLogH 组的 AR 步长控制器极限环】去掉 dt_max 上限（x = ∞）后合并表示在每一格都更差

**Mistake**: 论文说“H4 的误差就是 cap 的误差”，计划据此把“x = ∞（无 cap）”列为待测行，预期合并在更大范围内占优。实测相反：`--dt-max-power 0` 下合并 S–B 的 ε 为 1e-4 … 5e-2（split 处处更好；标准 cap 下合并 ε 3e-10），两个时间单位内 19880 条 `Large_energy_error`。

**Root cause**: 合并三体组的 Hermite 块步长变成 ~1 个时间单位后，AR 的步长控制器在块内进入极限环：ds_init 0.00153 → 放大到 ~0.196 → 被能量控制器反复折半（“初始步永久减步”只对 step_count < 5 生效，之后是临时折半，随后又放大）。标准 cap（dt_max = P_in/3）下每次着陆都重置步长序列，极限环无法形成。与 KL 四体在 Hermite driver 里 ds_init 偏大 20× 的问题同族（上一条 κ_root 条目的附带发现）。

**Prevention rule**: ① 合并 BTLogH 组依赖 Hermite cap 作为步长重置的节拍——“x = ∞”的坏结果不是表示的性质而是控制器的缺陷；修控制器（或给组加 `info.dt_limit`）之前，不能把无 cap 的结果当作表的输入，PeTar 迁移把它列为前置条件；② 任何“改一个运行参数后误差跨量级”的现象，先查控制器告警行数（`grep -c '^Large_energy_error'`）与 `ds_new/ds_init` 分布，再谈物理。

### 2026-12-17: 【星团 (re)start 警告风暴——非分层少体组的 BTLogH ds 估计偏大】两种模式都有，是百分位能量离群与 `adaptive ds` abort 的来源

**Mistake**: 星团基准里出现百分位量级的能量误差离群值（mode 0 seed 2 1.8e-2、mode 1 seed 7 3.5e-2，后者全程没有一次 gate 否决），seed 3 / 4 在两种模式下都以 `adaptive ds below time resolution` abort；一度在新判据里找原因。

**Root cause**: 诊断 run（seed 7，1 分钟）的告警普查：18.7 万条控制器干预中 76% 发生在该组 (re)start 后的前 5 步，全部是“把 ds 降到 ds_init 以下”（从不放大），来自 2 / 3 / 4 成员的非分层少体组（两条可比的双星）——BTLogH 的 Kepler ds 估计对非分层组偏大，每次组重建都重复一遍。与判据无关：mode 0 / 1 都有，逐跃迁注入 |ΔE| ≤ 1e-9。

**Prevention rule**: ① 星团里的大能量误差先按“告警行数 × 发生阶段（restart 后前 5 步）× 组成员数”普查，再归因到判据；② 判据的量度是逐跃迁注入（`GSA:` 行），能量误差终值混有控制器噪声；③ ds 估计对非分层组的保守化是一条待办的控制器修复项，列为 PeTar 迁移的前置条件之一。

### 2026-12-18: 【孤立标定的 Hermite cap 约定不是生产 regime——两种表示的误差和成本都随着陆频率改变，表 v1.2 在星团里判反】

**Mistake**: 表 v1–v1.2 全部在“论文 cap”约定下标定：`--dt-max-power` 取 ≤ P_min/3（合并组每三分之一内轨周期着陆一次）、`-e 1e-4`、10 条外轨。用它跑星团（IC v3，dt_max = 2⁻⁷ ≈ 1.5–16 P_out，默认 `-e` 1e-10）：前 3 个时间单位内 mode 1 的墙钟是 mode 0 的 5 倍（seed 2 到 t=1：m0 140 s、强制 merge 166 s、m1 722 s、强制 split 743 s），同一输出时刻的能量误差大 20–1700 倍（seed 6 t=1：6.3e-5 对 3.7e-8；seed 7：4.2e-4 对 9.3e-7；5 个可比 seed 里 4 个如此，seed 2 两者都有 ~1e-4 的共同来源）。孤立“长块”复测（dt_max = 8 P_out，80 P_out，同一 IC）：合并表示在 `-e 1e-4` 下误差 1e-2 … 0.5（S–B R = 2.7e-5：3.7e-2；内轨圆轨道的 ts4d：4.7e-1），`-e 1e-8` 下 2e-5 … 3e-4，`-e 1e-10` 下 |dE| 1e-6 … 6e-6，即 |dE/E0| 1.4e-8 … 1.5e-7（每次 2.6e5 … 1.6e6 次控制器干预，数十到数百秒；以上合并侧为 |dE| 绝对值，E0 = −52.9）；拆分表示的误差与 `-e` 无关（|dE|：e_in = 0.9 为 4e-5 … 7e-3，即 |dE/E0| 4e-7 … 1e-4；e_in = 0 为 3.3e-7，0 次干预，0.7 … 6 s）——与论文 cap 下“拆分好三个量级”的顺序相反（完整表 `/tmp/gs_lb10.md`）。合并组长块还有两种失控形态：时间失控（ts3_13 B–B R = 2.7e-3、`-e 1e-4`：451 s、2.9e8 步后输出记录在 t = 32 而非 t_end = 0.57；默认构建 150 s 内 time 到 4.25，单次 integrateToTime 2900 万步；ts2_15 S–B R = 2.7e-2、`-e 1e-10`：75 s 内 time 到 2.4 / 0.18）和控制器支配（ts3_04 B–B R = 9e-8：75 s 才到 t = 0.036 / 98）。

**Root cause**: cap = P_min/3 让 AR 积分器每 0.3 P_in 就 (re)start 一次，步长序列不断重置，两种表示都被压到 1e-10，网格量到的是 restart 噪声；块一长，合并侧由控制器极限环（误差 ≈ 100 × 容差，见 2026-12-17 条）主导，拆分侧由“两次着陆之间扰动体冻结”的误差主导（不归能量控制器管），成本结构也反过来（下一条）。

**Prevention rule**: ① 标定约定必须复现生产 regime 的着陆频率：dt_max 取若干倍 P_out（`GS_BLOCK_POUT=8`），容差用 driver 默认值，不是论文 cap；② 每个网格单元同时报 ε、控制器干预数和墙钟，只报 ε 的交叉不可信；③ 星团（或任何 dt_max ≫ P_out 的环境）才是验收测试，孤立网格只是定位；④ 内轨偏心率是拆分表示误差的主参数（长块里 e_in = 0 时拆分 6e-9、比合并好 16 倍；e_in = 0.9 时拆分 4e-7 … 1e-4、比合并差 30–1000 倍），网格要带 e_in 维度；⑤ 同一合并三体在 AR driver（11-04 构建，`-e 1e-10`）里 80 条外轨 1e-9、0 次干预，而 Hermite driver 的长块里 |dE| 5.7e-6（|dE/E0| 1.1e-7）、2.6e5 次干预——两个 driver 对同一 AR 积分器的初始步长就差 20×（2026-12-17 KL 条），控制器修复从 driver 层的 ds / 控制参数差异入手；⑥ 长块合并 run 的完整性检查加两条：末记录时间必须等于 t_end（不是更大——时间失控时 driver 只在全局时间越过 t_end 后才停，或跑到 2^k），以及“步数 / (t_end/P_in)”超出预期 10 倍即判为控制器支配；quiet 构建看不到 time，用默认构建短跑 60 s 看 `Large_energy_error: time` 的走向。


**Update（2026-12-20）**: abort 修复（`c61cdc9`）后的干净复测确认反转不是 abort 造成的假象：ts7v4（7 seed × m0/m1、默认 `-e`、t = 0.5、单线程）14/14 全部完成，窗口内 max |dE/E0| m1/m0 = 2×–1e4×（m1 1.4e-4–3.4e-4 对 m0 1e-8–8.2e-5，seed 1/5/6 最差），m1 慢 1–10×；误差量级落在控制器事件尺度（1e-4 跃迁，条目 1a），此时比较测的是着陆频率 × 控制器噪声，不是表示本身的优劣。

### 2026-12-18: 【拆分表示在星团里的成本来自质心的 Hermite 步与每次着陆的 AR 重启——孤立 N = 3/4 的测试看不到】

**Mistake**: 孤立网格只比精度，没比成本（成本列从未进 `grid_summary`）；星团里 gate 的 split 判定让 mode 1 慢 5 倍，才去读 profile。

**Root cause**: 被拆开的层级系统里，每颗内双星的质心是独立的 Hermite 粒子，在外轨近心点附近以 Aarseth 步长（~1e-5）走，每步一次 O(N) 力循环，每次着陆都重启该双星的 AR 积分（同步步 + 前几步的控制器干预）；合并组的质心是自由粒子，每 dt_max 才着陆一次。seed 2 到 t=1（m0 / 强制 merge / m1 / 强制 split）：`H4_step_group` 8.6e4 / 2.5e4 / 6.3e6 / 1.6e7，`H4_force_single` 2.9e8 / 2.3e8 / 6.9e9 / 1.8e10，`AR_step_tsyn` 1.7e6 / 1.2e6 / 3.8e7 / 7.6e7，`prof_H4_single` 6 / 5 / 152 / 387 s；seed 6 前 0.3 时间单位：n_ptcl = 2 的干预 1.09e6 次（全部在 restart 后 5 步内），mode 0 的合并组 8.8e4 次。

**Prevention rule**: ① 效率判据读 `prof_H4_single/group`、`H4_step_*`、`AR_step_tsyn` 和按 n_ptcl 分的干预数，不只看 `prof_tot`；② 孤立测试里力循环是 O(1)，拆分的这部分成本为零，不能外推到星团；③ 判据的边界若只按精度标定，在星团里会把成本高的表示判成“更好”——表要带成本维或判据对 split 加保守偏置。

### 2026-12-18: 【星团总能量归一化掩盖 AR 组的控制器误差】“合并表示在星团里很准”是量纲假象

**Mistake**: 星团 mode 0 的 |dE/E_tot| ~1e-7 … 1e-6（t=1），据此认为合并组在长块下没问题、极限环只是孤立测试的事；同一 driver 在 isolated 长块里对同一类系统给出 1e-2 … 0.5。

**Root cause**: 控制器干预的误差以组的结合能为尺度（`-e` 相对 `Etot_SD_ref`），一颗 a ~ 1e-5 的双星的结合能约 1e-3 E_tot：每次 1e-4 × E_bind 的泄漏折成 1e-7 E_tot。seed 6 mode 0 前 0.3 时间单位：合并的分层组（n_ptcl 3/4）8.8e4 次干预（每个组每条外轨 ~26 次），与孤立长块同一现象；4/7 个 seed 的 `adaptive ds below time resolution` abort 与 seed 7 的 1.6e-2 曾被写成它的极端形态——abort 实为另一机制（见下一条：组框架坐标的舍入地板），seed 7 的 1.6e-2 是 t ∈ (5, 9) 之间的一次未归因跃迁。

**Prevention rule**: ① 评估 AR 组的精度用 `dE_SD`（相对 SD 能量）和按组的干预数，同时给 |dE/E_tot| 只作总账；② 孤立与星团对比时先统一归一化（把星团的 dE_SD 乘 E_SD/E_tot）；③ “没有 abort、总能量误差小”不等于控制器健康，默认构建下数 `Large_energy_error`（按 n_ptcl / semi / steps 分桶）。

### 2026-12-18: 【`adaptive ds below time resolution` 有两种机制——星团 regime 的是组框架坐标的舍入地板，与 slowdown 无关】

**Mistake**: 把 Hermite driver 里的 `adaptive ds below time resolution` abort 归到 slowdown（邻居列表为空 → pert_out = 0 → κ 取上限），并在 `-e 1e-10` 下反复重跑星团去找证据。

**Root cause**: 逐步能量监视量 E_sd = ekin_sd + epot_sd − etot_sd_ref 用组的**绝对坐标**计算：一对近抛物线双星（a ~ 3–5e-5，e ≈ 0.99998–0.999996，近心点 r_p ~ 2e-10 … 6e-10，来自紧凑层级的偏心率激发）离组原点 |x| ~ 4e-4，相对距离在每次 drift 回写时带 ε|x|/r ~ 1e-10 … 1e-9 的相对舍入，与容差 1e-10 同量级；缩小 ds 不降低这个噪声，控制器在近心点把 ds 连降 6–8 个量级，dt = ds/gt 落到时间地板 4ε·max(|t|, |t_end|) 之下 → abort。判据：κ_root 强制为 1（`--slowdown-timescale-max 1e-6`）时 seed 3 / 5 仍在第一块 abort；无扰动体的孤立复现在根 slowdown 开 / 关两种设置下 abort 时刻相同；30 位 MPFR 构建同 IC 零次控制器干预；CM 框架的 AR driver 同 IC 不 abort（那里地板只有 2ε）；seed 5 的 abort 组所有节点 κ = 1、pert_out = 0，误差停在 1.0–2.2 × 容差、不随 ds 下降。另一种机制才是 slowdown 的：`--slowdown-ref` 极小 + `--slowdown-timescale-max` 极大时（论文 cap 约定），无邻居的组 κ_root = timescale/period 取到 ~1e13（2026-11-18 条、BUG note 的签名：gt_drift_inv ~ −1e-11、time = 0）；按设计 BLogH 的 ds 估计对根节点用真实周期、κ_root 不拉长 ds（`calcEffectivePeriod` 对叶子用各自的内层 κ，根节点的 κ_root·P_out 只作为最快层级的候选、κ_root ≥ 1 时永不是最小；扰动只经 `calcPertScale` 调制）——T5 里 κ_root = 20.8 与 κ_root = 1 的 ds 相同、slowdown frame 里都是每个内轨 17.6 步；不同的是重启后首步的误差（570 对 3.6 × 容差），这是尚未归因的重启效应而不是欠分辨（2026-12-20 更正，见下一条）。κ_root ~ 1e13 的论文 cap regime 本次没有重测。

**Prevention rule**: ① 见到该 abort 先读 abort 行与末段 `Large_energy_error` 再动 slowdown：κ 全为 1 且 `err/max` 钉在 1–3、ds 已降 6 个量级以上 = 舍入地板；κ ~ 1e13、gt ~ 1e-11 或为负 = κ 上限机制；② 容差 1e-10 配组框架双精度坐标在 |x|/r_p ≳ 5e5 的近心点不可达，控制器需要舍入地板 floor = C·ε·max_ij (U_ij/E_scale)(|x_i|+|x_j|)/r_ij，用 max(|ΔE_sd|/E − floor, 0) 对容差（2026-12-18 已实现：`calcEnergyRoundoffFloor`，机制与验证见 `docs/ar-controller-roundoff-floor_notes.md`，回归在单元测试 S12；实现时实测到两条设计约束：恢复 / 放大 ds 的比值必须留在原始误差上——用扣减后的误差会让控制器把有效容差放宽到地板（S6_s1 t = 0.05：|dE/E0| 2.3e-5 对 9.8e-7）；粒子坐标必须下标访问，PeTar 的 `pos` 是 `F64vec`）；③ 诊断顺序 = 先做秒级最小复现（三体 + 一条近抛物线双星），再做 MPFR / CM 框架对照，星团级重跑放最后；④ `-e 1e-8` 的“恢复”run 不是出路：星团里 1e-3 量级的离散能量跃迁（seed 2 t ≈ 1.24：2.5e-3；seed 7 t ∈ (5, 9)：1.6e-2）在默认容差下同样出现，来自 Hermite 侧的时间步系数而不是 AR 容差——seed 2 把 `--eta-4th` 从 0.1 收到 0.01 后 t ≈ 1.24 的跃迁消失（−8.8e-5 → +6e-6 一带），但别处又出现 ~5e-4 的跃迁（`--eta-2nd` 1e-4 时更差）；默认 η 下总能量误差对判据比较没有分辨力；⑤ abort 修好之后先看它掩着的东西：修复后的 seed 1 / 4 立刻显出 1.3e-4 … 1.8e-4 的能量跃迁（t = 2.0 … 4.5，组内粒子能量 `dE_SD`）。区分“跃迁是不是地板造成的”的办法是插桩构建逐个打印 floor-limited 步、按输出区间（stderr 的 `CM:` 标记）对齐统计：seed 1 的 706 个 floor-limited 步集中在 t = 1.16–1.19 和 1.91–1.94，跃迁区间内为 0，且 700 步的那段能量是平的——跃迁属于控制器重启后大误差被接受的那一类（区间内每 0.03 时间单位 2e4–6e4 次干预、误差达 7e4 × 容差），归计划条目 1a。⑥ 控制器“一次缩减后即接受”的规则（`check_flag=false` 路径）实测：seed 1 前 2.4 时间单位里 6.2e5 个重做步带着超容差的误差被直接保留（中位 2.1×、90% 7×、99% 21×、最大 377×；floor/tol ≤ 0.28，与地板无关）——有效逐步控制其实是名义容差的 2–20 倍，评估任何控制器改动都先拿这个口径当基线（见 `docs/ar-controller-roundoff-floor_notes.md` §6）。

### 2026-12-20: 【κ_root 与内层 κ 的机制不同——BLogH 的 ds 对根节点用真实周期，分辨率要在 slowdown frame 里数】

**Mistake**: 把 T5 里“κ_root = 20.8 时每个物理内轨 0.83 步、重启后首步误差 570 × 容差（κ_root = 1 时 17.6 步、3.6 ×）”读成“κ_root 不进 ds 估计器 → 首步欠分辨 κ_root 倍”，并一度提议把 κ_root 加进估计器——这正是 2026-09-14 条（LogH sum gauge 误乘 κ，85bb681）已经更正过的那类设计错误。

**Root cause**: (1) 在物理时间里数步数：0.83 步/物理内轨就是 17.6 步/slowdown-frame 内轨（后者被 κ_root 拉长），分辨率按设计是名义值；(2) 没有对着 `information.h` 核对估计器就下结论：`calcEffectivePeriod` 对叶子和内节点各用**自己那一层**的 κ（叶子的 P·κ 是 BLogH 论文基线），根节点的 κ_root·P_out 只作为“最快层级”的候选进入 `P_eff_min`（κ_root ≥ 1 时永不是最小），扰动只经 `calcPertScale` 调制 ds——根 slowdown 由 Hermite 扰动决定，它只拉长物理时间步，不改变 ds，代码与设计一致；(3) 首步误差变大发生在 ds 相同、slowdown-frame 步相同的前提下，所以它不是分辨率问题，而是重启（再入）时与 κ_root ≠ 1 有关的某个环节，尚未归因。

**Prevention rule**: ① 凡是把什么归因到 κ 对 ds 的影响，先读 `calcEffectivePeriod` / `calcBLogHDsIter` / `multiplyDsByNodePotentials` / `calcPertScale`，写明哪个 κ（叶 / 内节点 / 根）从哪里进入；ds 必须用真实周期，不能让 κ_root 拉长步长；② 分辨率在 slowdown frame 里数（步 / (κ·P)），不在物理时间里数；③ κ_root > 1 时首步误差更大，在测清楚之前只能叫“重启效应”，不能叫欠分辨，更不能据此改估计器。

### 2026-12-20: 【星团 1e-4 能量误差 = 拆分层级的单极近似】外层轨道只受组 CM 的单极力，内层组的潮汐功没有反作用——与 η、dt_max、κ 无关，合并表示好 2.5e4×

**Mistake**: 把 ts7v4 里 m1 的 1e-4 能量误差先归给 AR 控制器（“一次缩减后被接受的步”通道、重启首步），又凭 `dE ≈ dE_SD` 宣布“误差全在 AR 组内”。两个结论都错：该通道的带符号和 ≤ 2e-6（seed 6 的首次跃迁区间里一步都没有）；而 `dE ≈ dE_SD` 在 κ ≈ 1 时对 Hermite 侧的误差同样成立，根本不是分离。

**Root cause**: 误差是**拆分层级的表示误差**：层级系统没被合并成一个 AR 组时，外层轨道由 Hermite 部分积分，扰动体只感受到内层组 CM 的单极力；内层组的内能却被扰动体的完整潮汐场改变（`etot_ref_ += dt·Σ m v·pert` 跟随这部分功），扰动体轨道上没有对应的反作用功。因此它不随 η（0.1/0.025）、dt_max（2^-7/2^-10）、slowdown cap（1/600）变化，量级 ~ (a_in/a_out)²·|E_out|，随外层轨道相位摆动。星团 IC 自带 15 个 pair 组：m0 把它们并成 n3/n4 组（组内全对，1e-9），m1（潮汐门）把它们留成 κ = 1 的独立双星、伴星在 a_out ~ 5e-4 上绕转，所以 m1 从 t = 0 就暴露（第一个 dt_max 内 1e-5，按外层轨道时标摆动 1e-5 … 9e-5），m0 只在临时拆分时暴露（seed 1 t ≈ 2.25：−5e-4/+2.6e-4，与双星 302/443 的参考移动 −8.2e-4/+2.95e-4 同步）。孤立复现：两个 a = 6.5e-5、e = 0.5 的双星，外层 a = 4.5e-4、e = 0.3——拆分（`--r-group 2e-4`）max|dE| = 2.55e-4，且 η/4、cap 600、dt_max 2^-10 下数值逐位相同；合并（一个 n4 组）9.7e-9；纯 Hermite 9.7e-6。另：各组的 `err_real` ≤ 3e-7、切换前后真能量差 ≤ 4.4e-16（3700 次事件），AR 与切换层都是干净的。

**Prevention rule**: ① 能量误差归因的固定顺序：逐组 `getEnergyError()`（AR 自洽性）→ 切换前后真能量（`ADJUST_GROUP_DEBUG` 的 `Group transition` 行）→ η / dt_max 扫描（区分截断误差与表示误差）→ 孤立复现器（2–4 体，合并 / 拆分 / 纯 Hermite 三种表示对照）；② `err_real ≈ 0` 只说明 AR 积分跟得上自己的参考，参考本身含扰动功——不能据此说“组内能量没变”；③ 比较成组准则时，总能量误差度量的是“层级保持拆分的时间”，即合并阈值本身，不是积分器质量；④ 孤立复现器与命令在 `/tmp/gs_split/`（mk3.py、t3.dat、q4.dat；`--r-group 1e-6|2e-4|3e-3` = 纯 Hermite / 拆分 / 合并），可提升为 `group_switch_test.cxx` 的用例；⑤ 拆分表示要守恒，需要给扰动体加上成员的多极反作用力（以及能量评估里对应的势能项），或者改用对表示不敏感的度量（对照参考的轨道元素）。

### 2026-12-20: 【脚本拼命令丢选项名 + IC 速度写错列】`--g-func 1 $gs` 里的 `1` 不是 `--group-switch 1`；切向速度写进 vx 列得到径向轨道——首近心点在 0.0909 P 是签名

**Mistake**: (1) 用循环变量只放选项值（`--g-func 1 $gs`），两次把 m1 跑成 m0，差点把“m0 的 1e-9”当成“m1 在细输出步距下不跳”。(2) 手写 IC 把轨道速度写进 vx（与位置同向），得到 e ≈ 1 的径向轨道：纯 Hermite 下“圆轨道”在一个周期内塌到 r ~ 1e-6，成组后 AR 报 `adaptive ds below time resolution`，我一度当成积分器问题查了很久。(3) 把 `-G 1` 当成“读组配置”，其实它是引力常数；组配置是 IC 文件末尾的一行（无预置组写 `0`），缺了会 assert。

**Root cause**: (1) 变量里只有值没有选项名，多一个位置参数被静默忽略；(2) 首近心点时刻 t = (π/2 − 1)/(2π)·P = 0.0909 P（径向轨道从 r = a 落到中心）是“速度径向”的精确签名，与“圆轨道双星被积崩”无法区分；(3) 选项名凭记忆。

**Prevention rule**: ① 选项名与值一起写死在命令里；跑完先看 stderr 开头的参数回显（`group_switch_mode : 1`）再解释结果；② IC 写完用 t = 0 记录的粒子列核对 pos·vel ≈ 0 与两体元素；遇到“稳定系统一个周期内塌缩/飞散”，先查 IC 的速度方向，再怀疑积分器；③ 强制合并/拆分的对照开关（当时的 `--group-switch-r2`，2026-12-21 起改为边界 `1e-30` / `1e30`）只影响后续决策，不改变 t = 0 的初始成组。

### 2026-12-20: 【v1.1 偏心乘子违反论文判据】论文结论是“判据可粗略只由 R 定义、偏心依赖弱”，乘子把边界抬 10–50× → 论文意义下“太强该用 BTLogH”的系统被拆分

**Mistake**: 表 v1.1/v1.2 在论文 R_c 之上加了偏心乘子（SB ×50 @ e_o≥0.2、BB ×10 @ e_o≥0.3，2026-12-17 驱动网格测量），星团 IC 的层级外轨道 e_o ~ 0.2–0.3 正好吃满，结果 R_min 高出论文边界 2–3 个量级的系统被判“拆分”（trace: SB 1.4e-5 vs 论文 2.7e-7 的 52×；BB 0.009–0.0126 vs 论文 S32 值 1.6e-3 的 6–8×）——恰好是论文说“太强、该用 BTLogH（合并）”的区间。

**Root cause**: (1) 论文（`BTLogH/r1/paper.tex`，boundary 节 summary）的总结论是“dependences on the mass of the perturber and on the eccentricities are relatively weak, the criterion can be roughly defined by R”——偏心不修正；(2) 论文自己注明交叉点依赖 Hermite cap 约定（“a smaller cap would move it to larger R”），12-17 的网格测量继承论文 cap 约定族（12-18 lesson：非生产），把 merged 侧的重启/近心误差当地板，交叉点被抬高；(3) 拆分侧的单极能量误差没进同一标尺。运行时验证（不改代码，`--group-switch-eo-g32/64/128 1 --group-switch-eo-g-bb32/64/128 1`）：seed 6 的 dE 从 1.15e-4…1.66e-4 降到 −1.4e-6…+4.3e-6，transitions 1082 → 655（= m0 水平 651）；7 seeds 里 6 个回到 1e-6–1.9e-5（≤ m0 量级），seed 2 不变（η 依赖的 Hermite 侧机制，另案）。残余 ~1e-6–1e-5 来自论文边界下仍拆分的弱潮汐候选（如 BB R_min=1.2e-3 < 1.6e-3），量级与论文交叉点定义一致（拆分误差 ≈ BTLogH S32 地板）。

**Prevention rule**: ① 修改判据前先对照论文原文的方向与总结论（本例：方向代码本来就是对的，错的是边界数值）；② 标定测量换约定（cap、着陆频率）后，必须回到论文/生产的判据方向上复核一遍；③ 改默认值之前先用运行时选项做 A/B（本次零代码改动完成验证）；④ 论文 cap 约定族的测量永远给出“抬高的交叉点”，不能直接当生产边界。

### 2026-12-21: 【输出间隔会扰动轨迹】写输出会重算并写回组员坐标（末位舍入），密近相遇把它混沌放大——seed 2 换 -o 后误差 1.45e-4 → 4.05e-4

**Mistake**: 把 seed 2 的能量误差数值（2.2e-4 相对）当成一个可比较的量，并引用 `-o`/`-t` 不影响轨迹的旧验证（那是 seed 6、旧判据默认下做的）。

**Root cause**: 输出路径（`calcEnergySlowDown` → `writeBackGroupMembers`，以及 checkpoint 写出）会把组员绝对坐标从（质心 + 相对）重算写回，带来 1e-16 级舍入差异；在 seed 2 的密近相遇（t ≈ 0.011–0.020，(49,151)/(1,483,233,241)/(186,474) 反复拆组重组）中被混沌放大：同一初始条件、同一物理选项，`-o 3` 与 `-o 8` 在 t≈0.0047 就分叉（事件序列第 12 个起不同），误差 4.05e-4 对 1.45e-4。所以"单次混沌事件的误差幅度"不是可复现量，只有量级（1e-4）可靠。

**Prevention rule**: ① A/B 对比必须同 `-o`（以及同 `-t`、同二进制）；② 密近相遇主导的能量误差只报量级与机制，不把具体数值当判据证据；③ 两条旧验证（"`-o` 不影响轨迹"、"dbg 打印不影响数值"）只在无密近相遇的样本上成立，不能外推；④ 若要真正消掉输出副作用，需查 `writeBackGroupMembers` 的写回路径（是否 link 模式下覆盖 AR 组员数据）——开放项。

### 2026-12-21: 【判据参数化要防过拟合】12 个边界选项（分档表 + 偏心乘子）收敛成 3 个（每类一个论文值 + 一个步长斜率）——误差控制交给 AR 能量阈值

**Mistake**: 表 v1/v1.2 用 6 个 R_c 分档条目 + 6 个偏心乘子共 12 个开关参数描述一个本质上一维的判据（潮汐强度 R），其中 64/128 档与乘子都来自同一个非生产标定约定的网格测量——参数越多，越容易把标定噪声当成物理。

**Root cause**: 论文的结论本来就够用：(a) 判据可由 R 单独定义，偏心依赖弱；(b) H4 误差不随子步数变，BTLogH 误差由子步数决定 → 分辨率依赖用一个幂律因子（斜率 4，复现论文 B–B 交叉 1.6e-3→5e-6）即可；(c) 合并侧若欠分辨，AR 能量阈值自动缩步修正，代价可控——判据不需要为它留安全边际；(d) 舍入极限（round-off floor）是独立机制，不该影响切换的步长尺度。

**Prevention rule**: ① 判据参数化先问"这个依赖论文是否给了一维关系"——能一维就不要多维表；② 误差控制优先委托给既有的自适应机制（步控制器），不把安全边际编码进阈值；③ 每加一个参数都要能说出它对应的独立物理量，说不出的删掉；④ 验证策略：默认档（ds_scale = 1）必须与已验证结果逐位一致（本次 7/7 seeds bitwise），非默认档只做冒烟（--ds-scale 0.5：seed 6 dE 1.7e-8、9 次门判决、11 s）。

### 2026-12-21: 【"层级前提"把相遇区排除在判据之外】K_enc 撤销——穿轨候选照常按 R 判，BTLogH 本就处理非层级系统（论文：ds 自动调整 + e-auto-step）

**Mistake**: v1 的门加了一个"层级前提"（外轨道近心点 > K_enc×内层远心距才判潮汐强度，穿轨的回退到 legacy），并暴露成参数 `--group-switch-kenc`。对多数穿轨情形它其实是空操作（穿轨时 R 天然大，门照样放行），真正的效果是把相遇 regime 移出判据的管辖——而论文明确说 BTLogH 的 ds 从树结构自动调整、配 e-auto-adjusted step 处理深近心点，"handles unstable systems as well as stable ones, no switch back"，非层级系统不该被排除。

**Root cause**: 把"R 公式在层级近似下推导"误当成"R 公式只在层级几何下可用"；R 本身就是最近距离上的潮汐力比，对穿轨几何照样是合法量度，且数值巨大（r_apo_in/r_peri > 1）→ 自动判合并。

**Prevention rule**: ① 给判据加"适用域前提"前先问：公式本身在该域是否仍有物理意义（有 → 直接用，勿加开关）；② 测试/诊断用途的东西不进生产类：r2 覆盖、trace、audit 连同其全部状态（manager 字段、`GroupSwitchTrace` 类型、积分器成员、访问器、驱动选项、测试 Makefile 的调试宏）当日整体删除，不留"半个特性"（见同日【清理诊断代码】条）；③ 验证：撤 K_enc 后 6/7 seeds 逐位不变，seed 1 的一个穿轨候选开始被门管辖，max|dE/E0| 5.7e-6 → 1.6e-6（transitions 526 → 2751，该轨迹混沌分叉后的计数）。

### 2026-12-21: 【清理诊断代码要按标识符全量清单，不留"半个特性"；新成员沿用文件原有初始化风格】测试/打印专用的类型和变量不进生产类

**Mistake**: 用户要求清除积分器 727–733 行的测试变量时，只把这四个成员及其触点包进 `ADJUST_GROUP_DEBUG`，却让同一特性的其余部分留在生产代码里：manager 的 `group_switch_trace`/`group_switch_audit`/`group_switch_r2_force`、只为打印而存在的 `GroupSwitchTrace` 类型与 `printGroupSwitchTrace`、`tidalGateOK`/`groupedCriterion` 的 trace 出参、只服务 GSA 行的三个访问器；同时新加的 manager 字段用了类内直接赋值（`= 0`、`= Float(3.0e-7)`），与该类"声明不带初值 + 构造函数初始化列表按 `#ifdef` 分段"的原有风格完全不符。

**Root cause**: 只盯着被问到的那几行做"最小改动"，没有先列出该特性的全部标识符再决定去留；加字段时没有对照同类里已有字段的写法。

**Prevention rule**: ① 判定某样东西是测试/诊断用途后，先 grep 出它的全部标识符（manager 字段、类型、成员、访问器、驱动选项、测试与 Makefile、脚本里的选项与预期模型（边界函数、`expect` 字段）、文档），逐个删除或全部一致地门控——"只整段打印的类型"一律不进类；② 能被生产参数复现的测试开关是冗余的：强制拆分/合并 = `--group-switch-rc-sb/bb 1e30`（门对一切候选否决）/ `1e-30`（一切放行），与原 `--group-switch-r2 2/1` 在 seed-6 窗口逐位相同；③ 新增成员照抄所在类的既有写法（本文件：声明 + 构造函数初始化列表，`#ifdef` 分段与声明顺序一致，`print()` 一行一个参数），注释只写机制、不写版本号和修改日期（4 天后在 IOParams help 文本上重犯——见 Documentation & Units 2026-12-26 条；该规则已升级为 `AGENTS.md` → Key Conventions 的硬规则）；搬完后在 PeTar 的组合旗标集（`AR_G_FUNC_BTLOGH` + `ADJUST_GROUP_PRINT`）下用 `-Wall -fsyntax-only` 编一遍查 `-Wreorder`（本次初始化列表顺序写反，到 review 才发现）；④ 验证：重建"清理前"源码（HEAD + 保存的 diff 打补丁）与清理后分别在生产旗标集和调试旗标集下跑同一窗口，物理列逐位相同（本次两组均逐位相同）；单元测试 137/137（double 与 MPFR，调试宏已从测试构建移除）。

### 2026-12-21: 【两个判据串联否决=冗余——合并按“管辖域”划分，每个候选恰好一个裁判】慢化规则管配对与纯二元，潮汐门管层级

**Mistake**: 潮汐门以增量方式加在旧判据链末尾（κ 先、门后），强潮汐区两票同向（第二票无信息）；用户指出冗余后改为管辖域划分：门的作用域（≥1 束缚成分 + 束缚非退化外轨道 + BTLogH + 模式 1）内门单独裁决，κ 不再串联；作用域外（两个单粒子、双曲外轨道、LogH、模式 0）旧规则照旧。

**Root cause**: 增量式加判据时默认“叠加条件”而非“重新分工”；κ 与 R 都是潮汐比形状但阈值含义不同（慢化参考值 vs 精度边界），串联把它们混在一条链上，重叠区成了双票。

**Prevention rule**: ① 合并同类量判据时先列出各自的信息源（κ 看环境、门看内侧几何与分辨率），确认重叠区同向后按管辖域切分，不留串联双票；② 判据函数返回三态（off/merge/split）而不是 bool，调用点写不出不一致的分支；③ 验证：模式 0 两种旗标集逐位不变、单元测试 141/141（S8 翻转锁定新语义：强扰动下层级不再被 κ 拆开、单粒子配对仍归 κ）、7 seed 生产旗标集 t=0.5 对比——该角落真实出现在 5/7 seed（种子 1/2/7 误差 6.0e-6→2.1e-6、2.2e-4→1.3e-6、3.1e-6→1.5e-6；种子 3/5 略差；4/6 逐位不变）。

### 2026-12-21: 【判据门槛不能跨（步长公式, η, dt_max, 容差）组合定标/使用；拆开侧误差=步长无关的表示下限（主）+步长相关项（次）；归因结论必须等跑完的日志】

**Mistake**: 把论文 P_in/3 细步下测的潮汐强度门槛直接用于块步公式的星团运行，7 seed 对比显示旧判据（全合并）反而更优（m0 优于 m1 的 seed 达 5/7）；归因讨论中又把一份**未跑完**的 out.log 当完整结果报数（eta=0.0025 报了 5.9e-7，跑完后实为 4.7e-6），一度据此支持“步长主导”的错误结论，并且向用户声称已更新文档而实际没有做。

**Root cause**: ① 定标区间是（步长公式, η, dt_max, 容差）的组合，论文帽是刻意细步的特殊点，交点不转移；② 拆开侧误差 = 与步长无关的表示误差（把内双星当一个点/潮汐功单侧记账；四星实验中 η、慢化帽、dt_max 全变而 2.55e-4 不变）+ 步长相关项（弱且饱和：η 细 40 倍只降 4 倍）——两个成分随 R 的占比不同，小 R 端步长项才主导；③ 读取正在写入的日志没有完整性检查（退出码/行数），报告与文档更新脱钩。

**Prevention rule**: ① 门槛的定标与使用必须在同一步长参数组合下，跨组合即重标定；② 报误差归因前确认每个运行 exit=0 且表格行数与 t_end 一致，分析代码加完整性断言；③ 归因先做“不变量实验”（改步长看误差动不动）区分表示误差与截断误差，再谈机制；④ 对用户陈述“文档已更新”前先确认编辑真的发生。

### 2026-12-24: 判据机制加复杂度前先测行为足迹——逐节点 break 检查在验证种群上从未触发，整体移除

**Mistake**: 4371574 以“per tree node”设计直接实现了逐节点门检查（break 侧对 binary tree 每个内部节点评估，深层否决逐 adjust 剥离），2026-12-23 统一化又把它重构成递归保留。作者复审质疑其必要性（树按束缚度重排，最不束缚的对本就是根），做移除实验：7 种子边界扫描种群逐位一致（该检查从未改变任何决策），仅人工构造的 S9 轻伴星案例生效——而那是表示成本，不是正确性问题。遂整体移除（checkBreak 只判根对，`subtreeHoldsOnItsOwn`/`tidalGateNode` 删除）。

**Root cause**: 加机制时以“物理上讲得通”为准，没有先量化它在验证种群上的行为足迹；讲得通 ≠ 有必要存在——`generateBinaryTree` 每次按 m_i·m_j/r^3 重排（最束缚在内、最不束缚为根），弱化成员本就会外迁到根，被既有结构语义覆盖。

**Prevention rule**: ① 给判据/积分器加分支或遍历前，先构造移除版做逐位 A/B（验证种群 + 构造案例），足迹为零且残留案例只是表示成本的话，不加；② 复杂度的举证责任在添加方：提交信息写清足迹测量；③ 依赖树/链表类结构前先查其重排语义，很多“深层检查”会被结构自身的维护机制覆盖；④ 单调用点的间接层（判据族的辅助函数、只为单一调用方服务的三态枚举/适配器）同样计入复杂度——本轮后续把 tidalGate/三态枚举/groupSwitchPartnerState 全部内联删除，行为逐位不变。

### 2026-12-25: 【表示/力律改动必须先过孤立复现器，并做"管辖域审计"】集群 35/35 全绿之后，评审的孤立三体才暴露 distance-split 宽双星的 1e-2 单极截断

**Mistake**: §3.6 单极关断的验证顺序是"集群窗口优先"——35/35 完成、误差 ≤1.3e-6、
3.6× 提速，据此写了验证记录；评审员跑 plan 自带的 t3/q4 孤立复现器才发现：
r_crit 之外的宽分层（a_in/r ≈ 1/3）单极误差 1e-2，成员求和是 2e-6。更早的
2026-12-23 统一判据删掉了 legacy 的 kappa 成组门（为回文对称），当时也不知道它
"顺带"保护着这个区间。

**Root cause**: 两个独立的删除叠加——kappa 门（第①层：强扰动候选直接拒）在
12-23 被删、always-resolve（第②层：精确力）在 12-24 被删；每一步单独看都自洽
（对称性 / 成本），但没有任何一处列出"这种表示状态下，哪条判据为它的精度背书"。
集群窗口不填充管辖域外的构型（r_peri,o > r_crit 的强交会在密集群里是瞬态），所以
35/35 全绿对该区间零信息量；7 样本跨量级的中位数还是单种子值（s5 同时占据 1e-6
与 3e-6 两格）。

**Prevention rule**: ① 改力律或表示（resolve / c.m. / 成组规则）时，验证顺序固定
为孤立复现器 → 单测 → 集群窗口，孤立用例必须覆盖判据的**每一条分开路径**（门内
分开、距离分开、根规则分开）各一个；② 删除一个机制前做**管辖域审计**：列出它是
唯一保护的构型，再决定是入档为限制还是先补判据；③ 回文对称等结构性质不能替代
精度管辖——删 kappa 门修复了对称性，同时删掉了 legacy 的第①层保护。

### 2026-12-25: 【拒绝成组不是修复表示精度的手段——被拒的对落到 Hermite 层积分得很差，且成员资格开关随潮汐相位振荡】成组侧扰动门在孤立用例与星团里全面劣化

**Mistake**: 为堵 §3.6 M2（距离分开的宽分层的单极截断）实现了"成组侧扰动门"（紧对在远处
强扰动下不成组，门限 R_c），单测 137/137（规则自身 13 条新检查全过）后进入战役：孤立
t3/q4 里被拒的对交给 Hermite 层——t3 a_in=6.5e-6 直接 abort（dt<dt_min，dE 6.7e-2），t3
2.2e-5 误差 7.2e-2（无门 3.5e-3、成员求和 4.0e-7）；每例成组/拆解事件 26–49 次（基线
2–9）。星团默认点 s2/s4/s5/s7 误差放大 76–1087×、s2 转换 36703 次（基线 230）、总耗时
2.3×，3e-6 处的谷消失。我在方案 1/2 的权衡里推荐了方案 1；作者对它的担心（"怕 Hermite
对宽双星计算不够精确"）才是决定性的。

**Root cause**: ① AR 组本身就是受扰双星的正确表示——拒掉它等于用 Hermite 积分紧双星
（AR 存在的理由）；② 成员资格开关把"表示切换"（带能量跃变与步长重置）绑在潮汐相位上：
扰动源距离随轨道穿越门限就触发一次拆解+重组；break 侧读群 c.m. 的陈旧状态、成组侧读新算
的单粒子态，两侧对同一状态给出不同判断，振荡再翻倍；③ 规则自身的单测只能证明"按设计
工作"，设计对不对只有孤立复现器和星团能量能回答——这次它们给的是否定。

**Prevention rule**: ① 表示精度问题优先在**力律层**修（同一组内切换受力方式），不要在
**成员资格层**修——后者每次触发都是一次带跃变的表示切换；② 任何可能抬高成组/拆解频率的
改动，把"转换次数"列为一等验证指标（本次 s2 160×）；③ 用户基于物理直觉的担心先用最小
实验证实/证伪再做方案权衡——权衡不能只靠架构推理（单一力律、循环终结、B-B 消解），架构
优点不能补偿数值劣化。

### 2026-12-25: 【全展开的步长切碎是结构性成本，边界值修不了；成本裁决必须过生产窗口】t=0.05 低估了它 10 倍

**Mistake**: 全展开（always-resolve）+ 高边界（rc_bb=1e-5）在短窗口（t=0.05）网格里复现出 135s 总成本（比已提交的单极版还便宜 1.7×，比条件展开便宜 2.3×，误差同级），据此几乎推荐方案 3；补跑生产窗口（t=0.5）后推翻：seed 5 在所有四个边界值（3e-6 到 1e-4）都跑不完 2700s，而已提交版 913s 完成、条件展开 2005s 完成。

**Root cause**: 全展开的步长切碎发生在“拆开-已展开”状态，由演化后期新形成的致密对触发——短窗口的初始条件里没有这些对，窗口越短成本越被低估；而边界值控制的是“何时合并”，不是“合并前已展开状态的力律”：调高边界只是推迟合并、不消除合并前的已展开窗口，调低边界则过度成组（2026-12-22 网格：1e-7/3e-7 处 888/1388s）。力律的成本要用力律修（单极/条件切换），边界修不动。

**Prevention rule**: ① 表示层的成本裁决必须包含生产窗口（至少 10× 验证窗口长度）——短窗口的初始 IC 不含后期形成的构型；② “修改边界值”不能作为力律成本的修复手段——先问成本产生在哪个状态（拆开/合并、已展开/未展开），修那个状态的力律；③ 单种子超时是硬裁决（不像误差受混沌影响）：设计对比里“能否在限定时间内完成”优先于误差比较。

### 2026-12-26: 【星团 AR 容差 `-e` 扫描先核对控制跑的 .par——默认是 1e-10；`-e >= 1e-4` 时容差完全不活跃，阶梯逐位相同】

**Mistake**: 设计 item 1a step B 的 eta 扫描时，按任务描述假定"星团默认 `-e` = 1e-4"，把 1e-4/2.5e-3/1e-2 当作扫描阶梯、以为 1e-4 是默认点（计划用它"补条件展开 s7 默认格"）；实际控制跑 `/tmp/gs_opt3/t05_ctl/gate3_s5` 的 `input.dat.par`/`out.err` 写的是 `e = 1e-10`（二进制默认），边界是 `group-switch-rc-bb = 3e-6`（不是清单里的 1e-6；cd7b674 已改名为 `--group-switch-tide-bb`）。更要命：1e-4/2.5e-3/1e-2 三个 run **逐位相同**（seed 7 全 33 行；seed 5 到 t=0.242 前逐位一致）——容差在这一段根本没激活，阶梯本身没有诊断力。

**Root cause**: `-e`（`energy_error_relative_max`）是**拒绝门限**而不是步长设定量：只有每步控制误差 `control_error_ctrl > energy_error_rel_max` 才缩 ds（`src/AR/symplectic_integrator.h:3865`）；自动 ds 估计的逐步控制误差本来 <1e-4，故 e >= 1e-4 时控制器从不触发（三次 run 同一轨迹、墙钟也相同）；收紧到默认的 1e-10 才激活（AR 步数多 2.3-8.7×），而平滑漂移率只变 0.8-3.8×——drift 是结构性（逐时间）而非控制器噪声（逐 AR 步）。

**Prevention rule**: ① 扫描前必须读控制跑的 `.par`/`.out.err` 核对 `F e` 与边界选项的实际值（改名后的选项名也以此为准），控制标志优先于任务清单的假设；② 设计 AR `-e` 阶梯前先做两点预检（如 1e-4 vs 1e-2）：若输出逐位相同说明容差未激活，阶梯无意义——应改以实际默认 1e-10 为锚点；③ 报告容差扫描时同时给 `dE/dt` 与 `dE/AR-step`：本战役 dE/dt 跨 1e-10→1e-2 只变 0.8-3.8×、AR 步数变 2.3-8.7×（dE/AR-step 反而 7-9× 大），据此判结构性；④ 松容差下多出来的是离散被接受的误差偏移（seed 5 t≈0.258：1e-4 瞬态 1.25e-3 后回落到 3.5e-5；2.5e-3/1e-2 永久 ~7e-2 平台），别与平滑漂移混报。

### 2026-12-30: 【KL 四体合并用例的 `--slowdown-timescale-max` 必须取 P_out/2（根因子 1）——取 t_KL 会膨胀整组、KL 根本不发生，“开/关逐位相同”是假阴性】

**Mistake**: item 2（ecc-auto-step 默认值）测量 KL 四体用例（S32/S128 默认边界下合并）时按任务书取 `--slowdown-timescale-max 54.23`（= 一个 t_KL）；合并臂 `--ecc-auto-step 8` 与关闭臂**逐位相同**（3.807e-6，S128 5.584e-8），照此记录就会写成“选项在合并群上无效”。

**Root cause**: timescale 上限只限制**无扰动根**的 slowdown：κ_root = timescale_max/P_out = 77.6，整组被膨胀（“whole group dilated”分支），内双星 e 停在 0.9000–0.9001、i_mut ≤ 0.37°（t = 5.5 内几乎不变，而拆开臂走完整圈外轨道），Kozai–Lidov 循环从不启动，e > 0.99 的门永不触发——不是选项无效，是被测现象没发生。拆开臂 κ_org = κ_ref·Π_in/Π_out = 4.5e-3–1.0e-1 < 1 → κ = 1，无膨胀，KL 正常发展（e → 0.999997、i → 179.8°）。bench 生成器的孤立用例约定就是 timescale-max = P_out/2（根因子 1）。

**Prevention rule**: ① 孤立合并用例若不该慢化根，传 `--slowdown-timescale-max P_out/2` 并在日志里核对 κ_root；② 一对开/关臂逐位相同时，先查“选项是否真的起作用”（`input.dat.par` + 门的触发条件），再下物理结论；③ 论文的 1.4e-7（BTLogH-S128 + n_sub 8）是 AR 驱动器的数字——Hermite 驱动器里合并 KL 为 0.164（拆开 2.5e-6），选项开到 8 反而 0.180（×1.8 AR 步），星团种群上从不触发（内 e 峰 0.75–0.88）：默认保持关闭。

---
## Documentation & Units

### 2026-09-17: `G` 常量规则在 SKILL 内部自相矛盾——单位制静默出错风险

**Mistake**: `SKILL.md` 的 Non-Negotiable Rules 要求"使用 `G_MSUN_PC_MYR = 0.00449830997959438`"，而同文件的选项表与 Common Pitfalls 写"`-G` 默认 1.0（Henon），需确认"。两处并列时，agent 在 Msun/pc/Myr 场景可能直接套用 0.004498（正确），但在 Henon 场景也可能沿用它（错误）；更危险的是 `-G` 与 `-u` 不一致时 SDAR 不报错，只静默给出错误的能量与轨道。同一文件内的配置审计（2026-09-17）才发现。

**Root cause**: 规则按"写作时最方便的角度"分散落笔——Non-Negotiable 层从"该用什么值"表述（只列出一个值），选项表层从"默认值是什么"表述（列出另一个值），两个片段各自孤立看都正确，从未被并列对照过。

**Prevention rule**: 涉及单位制的常量必须写成"合法值集合 + 必须与运行一致"的单一声明，而不是若干各自正确的片段。现行口径：`-G` 只有两个合法值 —— `G_HENON = 1.0`（unscaled / Henon 单位，C++ 默认）与 `G_MSUN_PC_MYR = 0.00449830997959438`（`-u 4`，Msun/pc/Myr）；C++ 运行与 Python 分析必须一致，否则结果静默错误。配置文件审计时，应专门对照"同一常量在不同章节的取值"。

### 2026-10-25: 归档=蒸馏到 lessons/owning note——plan 不设 Closed 记录区,完成项至多留一行指针(多次违反后明文固化)

**Mistake**: 归档操作连续三次(item 5 2026-10-22、item 4 2026-10-23、item 4/6 2026-10-25)把完整完成记录(根因/验证数字/否决理由)写进 plan 的 "Closed items" 区——违反 "plan 只放 open items + 指针" 规则;用户多次纠正后仍再犯,本次明文固化。

**Root cause**: 把"归档"误读为"在 plan 里把条目标记 closed 并留档",而规则的语义是**内容搬家**:完成记录的唯一合法居所是 lessons(预防/错误形状)或 owning reference note(机制/实现形状),plan 侧只剩指针。"closed 但留在 plan"既违反单一权威位置,又让常读文件持续膨胀。

**Prevention rule**: 关闭 plan 条目的动作序列:(1) 内容判形——Mistake/Root cause/Prevention 形状 → lessons;机制/实现/验证记录形状 → owning reference note;(2) 蒸馏完成、交叉引用补齐后,plan 中该条目至多保留一行指针(目标 note 路径+节号);(3) 不创建/不维护 "Closed items" 记录区。自查:归档 diff 里 plan 的净变化应接近"删多增一"。

### 2026-12-26: IOParams help 文本是给用户的引导——首段短名、`;` 只作换行、不写日期与补丁叙事

**Mistake**: 2026-12-15～12-26 的新选项 help 文本连续越界（`hermite.cxx` 的 `--group-switch-tide-sb/-bb/-slope`、`--ecc-auto-step*`，`ar.cxx` 的 `--ecc-auto-step*`）：9 个选项里 7 行超过 100 列，最宽 166 列（12-25 构建实测 `--ecc-auto-step` 156 列、`--group-switch-rc-sb` 146 列、slope 续行 166 列），首段 33～126 字符；2026-06 的原始写法首段 20～60 字符、整行 ≤ 103 列。两类具体错误：① `;` 被当句内标点写进括号——`--group-switch-tide-bb` 的 `(2026-12-25 conditional-resolve grid valley; the paper value 1.6e-3 holds in the paper-cap regime)`，而 `IOParams::printHelp` 在每个 `;` 处断行、`print()` 只取首段，结果 `-h` 在括号中间断开（实测 `…(production-regime scan: 3e-06`，括号不闭合）；② 文本夹带开发过程——日期、扫描代号（conditional-resolve grid valley）、slope 选项 166 列的设计论证续行。这是 Group Switching Criterion 2026-12-21 条 Prevention ③（注释只写机制、不写版本号和修改日期）四天后的同类再犯。

**Root cause**: ① 把 `description` 当普通字符串写，没有对照 `io.h` 的解析规则；② 把 help 当成记录设计依据的地方——它是面向用户的引导，用户要的是“这个选项做什么、怎么选”；③ 既有规则只躺在 lessons 里、且藏在标题无关的条目下，不在编辑时的读取路径上，也没有检查——记过不等于不会再犯（配置层的教训见 PeTar lessons Configuration Hygiene 2026-12-26 条）。

**Prevention rule**: ① 规则已升级为 `AGENTS.md` → Key Conventions 的硬规则（照抄相邻定义；首段短名、每段 < 60 字符、`;` 只作换行、逐项一行；不写日期/版本/补丁叙事）；改选项文本后跑 `<binary> -h | awk 'length > 100 && (/^ *--?[a-zA-Z]/ || /^ {30}/)'`，确认自己改的选项不在输出里。② 估行宽：长键首行文字从第 31 列起、续行缩进 32 列；一字符短键从第 11 列起、续行缩进 8 列——按长键算。③ 从 help 里删掉的设计依据（如 bb 门槛与论文值 1.6e-3 的适用域）落到 owning reference note，不随精简丢失。④ 规则只约束新增或修改的文本；存量超宽行（`-c`、`--n-neighbor-max`、`--r-group`、`--reverse-at`、`--time-error`）不在无关改动里顺手重排。

---
## Python Tools

### 2026-09-27: `readArray` 列数不匹配从 warning 改为抛错——列过剩静默丢列与列不足裸 IndexError 都是坑

**Mistake**: `DictNpArrayMix.readArray`（`tools/base.py`）在列数不匹配时只 `warnings.warn` 后继续执行：列不足时随后在 `_dat[:,icol]` 抛出无上下文的 `IndexError`（PeTar Pal5 会话读 2021 年 `data.status` 的直接崩溃点）；列过剩时静默丢弃多余列、不报任何错——错误的 reader kwargs（如 `external_mode` 选错导致中段插列）可产生静默错位数据，比崩溃更危险。

**Root cause**: 校验失败路径只照顾了"可能是有意的超宽读取"这一善意情形，未评估两种真实失败模式的下游后果；且 warning 文本不含类名与 reader 实际 kwargs，用户/agent 无法自助诊断（按文档穷举 kwargs 也试不到版本相关的 `spin_3d`）。

**Prevention rule**: 现行为：`ncol_check=True`（默认）且不匹配时抛 `ValueError`，消息含类名、文件列数、类列数+offset、reader initargs 与 legacy 提示（pre-2024-12 输出用 `spin_3d=False`）；有意读取列子集时先精确宽度切片或传 `ncol_check=False`（嵌套 readArray 本就传 False，不受影响）。通用规则：数据布局校验失败应默认 fail fast，"宽容继续"必须显式 opt-in。

### 2026-09-27: `fromfile` 字节错位默认抛错（实装 strict_mismatch）+ `loadtxt` 二进制检测——文档曾引用未实现的参数

**Mistake**: `fromfile` 对文件字节数与 dtype itemsize 不对齐只 `warnings.warn` 后继续：PeTar Pal5 管线漏 `-i bse` 时错位数据传导成 NaN → `np.histogram` "bins must increase monotonically"，崩溃点距根因三层；`loadtxt` 读二进制 `data.core` 抛裸 `UnicodeDecodeError`。且 PeTar patterns 文档早已写了 `strict_mismatch=False`（DSM interrupt 尾部填充场景），但该参数在代码中从未存在。

**Root cause**: 与 readArray 同类的"校验失败宽容继续"；文档先行描述了计划中的参数而未实现，形成 doc-code 脱节。

**Prevention rule**: `fromfile` 现默认 `strict_mismatch=True`：错位抛 `ValueError`（类名、字节数、itemsize、reader initargs、kwargs 提示）；已知填充/截断文件（DSM `data.interrupt`、petar.data 崩溃恢复 partial）显式传 `False` 读完整记录。`loadtxt` 捕获 `UnicodeDecodeError` 转为明确 `ValueError`（提示改用 fromfile）。新增文档参数必须同 change 实装，否则在文档显式标注"未实现"。

### 2026-09-28: NaN 能量误差断言把可自愈瞬态当致命错误——双曲俯冲 + 过期 ds 一步打出 15% 能量误差

**Mistake**: PeTar 开启 HARD_DEBUG 后 functional `std` 用例（双并合 IC，-u 1，-b 4）死于 `ASSERT(!ISNAN(integration_error_rel_abs))`（第 1 个区间内）。gdb 定位：组是 BSE 踢后的**双曲近距飞越**（etot>0，semi<0），`info.ds=0.0331` 是上个宽轨道时代的值、对该俯冲过大 ~40×：单个组合步穿越近心点，TTL gauge 反复变号（time_table 正负振荡 ±1.5e-8），单步能量误差 15% → `ekin_(1.98e7) < etot_ref_(2.14e7)` → LogH 型 `H = calcH(ekin-etot_ref, epot) = log(负) = NaN`。断言位于控制器回滚分支**之前**，且 NaN 参与的比较恒为 false——控制器本可 restore+减半自愈（负 dt 分支正是干这个的），却被断言抢先 abort。

**Root cause**: H 用 LogH 形式评估 gauge 域（要求 ekin−etot_ref>0），但单步大误差可把它推出定义域；"H 为 NaN"≠"状态损坏"——备份完好、误差是单步截断误差。另记两条 gdb/单位教训：(a) 函数**入口行**的条件断点在序言中评估 `this`，条件永假——本次四个 watchpoint 实验因此全部无效，必须在序言后（如 `dt_full` 行）设断点；(b) PeTar `-u 1` 是 galactic 单位 **G=4.498e-3** 而非 G=1——推 epot 数值/符号前先确认 G，本次因单位误判绕了远路（`epot=-1.6e6 @ r=2.8e-7` 在 G=4.5e-3 下完全正确）。

**Prevention rule**: NaN 能量误差改为恢复分支：restore 备份 + ds 减半重试（与负 dt 分支同构），终止仍交给 ds 地板/下溢与 step_count_max abort；真损坏（持续 NaN）会几何级减 ds 触发兜底。修复验证：该用例完整跑通 t=10、累计相对能量误差 4.4e-9、零断言；ar.logh.ttl.sd.cm 与 hermite 冒烟回归逐位不变。判据设计规则：**"检测量出定义域"类断言（NaN/log 域）必须先问状态是否可回滚**——备份完好时应走恢复路径而非 abort。

### 2026-09-28: SN 踢后双曲对的 ds 双重失配——中断路径丢失 ds 重估（重构回归）+ 能量标度 p_eff 低估飞越时标 2.4e5 倍

**Mistake**: 应用户要求补齐"BSE 事件后 ds 更新"。实施中发现两处独立缺陷叠加成步数爆炸（functional std 用例单区间 2.3M/11.3M 步，两个构建相同=既有问题）：(1) 881abf3 重构把中断路径的无条件 ds 重估（非 slowdown 分支保留的 `calcDsAndStepOption`）换成了 dg 门控——但 SN 速度踢不改变瞬时势能（dg≈0），门不触发，ds 留在事件前的宽轨道时代；(2) 双曲 p_eff 用能量标度 `2π√(|a|³/GM)`——高能掠射在 r≫|a| 处观测时低估穿越时标 ~(r/|a|)^1.5（实测 2.4e5 倍），osculating q 对近径向速度数值敏感（拟合 q=5e-12 vs 实际 r_min=2.8e-7）；再叠加 2 粒子组 `fix_step_option=later` 禁止 ds 恢复 → 近心点分辨率 ds（~1e-11）冻结整个区间，出腿以 dt~1e-12 爬行。

**Root cause**: ds 是"epoch 不变量"的设计对双曲一次性飞越不成立——近心点与出入腿的时标差可达 1e6；"两体一开始定步长然后固定"的语义只对椭圆双星正确。中断路径的 ds 重估在 slowdown 重构中回归丢失，说明该重构时未对照非 slowdown 分支的事件语义做等价审计。

**Prevention rule**: (1) 中断路径恢复 ds 重估：每次中断事件做廉价 O(N) 估算（刷新 ds_est_prev），提交只走单向 >2× 缩减门（`ds_candidate<0.5*ds_bk`），小幅变化/增长不动 committed ds——事件频繁也不抖动；(2) 双曲 p_eff 以当前成员间距的穿越时标 `2r/v` 为下限；(3) 双曲根的 2 粒子组 `fix_step_option=none`（椭圆双星保持 later）——允许近心点后恢复/增长 ds。验收：functional std 用例分钟级→1.27s、零步数爆炸警告、能量 4e-9；ar/hermite 椭圆冒烟逐位不变。性能问题先测再改：本例"每次 interrupt 检查"本身零可测开销（改动前后步数逐位相同），瓶颈全部在既有双曲失配。

### 2026-10-31: 【存在性≠真值 + .last 描述终态】sidecar 合并只注入非默认值;N_sd 须在最终 dump 后写(后行覆盖)

**Mistake**: output-meta sidecar 的首版 resolvePathInput 把 sidecar 全部声明值(含 false 默认)注入构造 kwargs,SDARData 的 `include_H_approx` 等按**键存在性**加列——显式 False 多出 8 字节列,`.last` 字节错配;且 `layout.N_sd` 在启动时写入,而 slowdown 对数在运行中变化,`.last`(终态)读取错配。

**Root cause**: reader kwargs 语义不统一(存在性 vs 真值);二进制 dump 的 per-run 计数(N_sd)是运行终态量,启动时不可知。

**Prevention rule**: ① 元数据合并只注入**非默认值**——默认值省略以保持"缺席"语义,通用层不依赖各 reader 的键语义;② sidecar 描述的是具体产物文件:时变量在该产物落盘后写入(解析器取后出现的同名键);③ reader 新增布局参数时应统一用真值判断(`if kwargs.get('x')`),避免存在性判断与自动合并机制相互踩踏。

### 2026-11-02: int()/float() 接受 PEP 515 下划线分组——`m1_m2` 配对值 token 被静默解析成数字

**Mistake**: sidecar 通用 token 解析器 `_parseMetaToken` 用裸 `int(token)`/`float(token)` 兜底判数字,PeTar `--add-mass-range 0.1_1,1_150` 写入的 `layout.add_mass_range = 0.1_1,1_150` 读回变成 `['0.1_1', 1150.0]`——`float('1_150')` 合法(PEP 515 数字分组),`'0.1_1'` 因含两个点侧失败保留字符串,混合列表绕过"全数值→数组"分支,LagrangianMultiple 构造时对 float 调 `.split('__in__')` 崩溃。

**Root cause**: Python 的数字解析接受 `1_150` 这类下划线分组字面量,与"下划线分隔的配对值字符串"(`m1_m2` 质量区间、`A__in__B` 交叉群)在 token 层面无法靠 try-int/try-float 区分;且测试矩阵只用默认质量分数,从未覆盖带 `--add-mass-range`/`--add-star-type` 的 data.process 变体,该路径一年无人走通。

**Prevention rule**: ① 字符串→数字的兜底解析遇到**含 `_` 的 token 一律按字符串处理**——合法数字 repr 从不含下划线(`_parseMetaToken`/`_isNumericToken` 已修);② 通用解析层凡新增"看似数字"的值域,先枚举生产者可能写入的 token 形态(配对值、区间、交叉名)再定规则;③ 功能冒烟须覆盖每个影响输出列的 CLI 参数至少一次非默认值(functional 新增 `lagr_variants`:mass-fraction/add-star-type/add-mass-range + 无 sidecar 旧读矩阵 + 缺 0.5 守卫,正是它首次抓出本 bug)。
