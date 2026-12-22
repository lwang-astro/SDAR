# BUG(已定性:病态参数组合): strict 配置下 AR `adaptive ds below time resolution` 崩溃 —— κ 分支切换 × 加性重标定残留驱动 `gt_drift_inv_` 变号

- **状态**: 调查完成(2026-11-18,两个 session);**最终定性:hermite 病态参数组合(极小 ref + 极大 timescale-max + 邻居半径使第三体进出列表),非算法本身缺陷;代码不改**(gauge 层三种修复方案均被否决:无条件 rebase 破坏辛结构、乘性缩放对链式累积量不成立、大跳变硬重同步有失败先例)。配置侧避免该组合即可(见"安全参数指引")
- **报告人**: BTLogH r1 分析 session(SDAR_blogh_method.ipynb 潮汐章节)
- **严重性**: 高(12 个 strict H4 run 中止)但成因是配置 —— 相关科学结论需按"影响"节处理

> **2026-12-18 补记**: 星团 regime（`--slowdown-ref 1e-6`、`--slowdown-timescale-max 0.03125`）下的同名报错是另一种机制——组框架坐标的舍入地板（κ 全为 1、无邻居时照样 abort），已在控制器里修复，见 `docs/ar-controller-roundoff-floor_notes.md`。本 note 的签名（κ 分支切换、`gt_drift_inv_` 变号）没有重测。

## 错误签名(EO9 T=1e-7,完整在 `~/localdata/SDAR_BLogH/trisb_scan/tide.T1e-07.EO9.h4strict.s64.err`)

```
Error! adaptive ds below time resolution in integrateToTime: ds=0 dt(one step)=-0
  dt_step_floor=2.1684e-19 gt_drift_inv=-1.05445e-11 time=0 time_end=0.000244141 step_count=1042
```

三个可疑点(原记录;调查后均已澄清,见"根因结论"):
1. **`gt_drift_inv = -1.05e-11` 为负** —— ~~链漂移的时间换算因子应当为正;负号说明 `calcGTDriftInv(ekin - etot_ref)` 的参数变号~~ **澄清:hermite 是 `-D AR_TTL` 构建,该值是 TTL 状态量 `gt_drift_inv_`(初始 = |U|/κ,沿轨迹链式更新),与 `calcGTDriftInv(ekin-etot_ref)` 无关;etot_ref 记账本身健康**;
2. **`time=0` 且 `step_count=1042`** —— 确认:每步 dt = ds/gt_drift_inv ≤ 0,negative-dt tripwire 无条件减半 ds 重试;`gt_drift_inv_` 在 backup 内,restore 恢复的是同一个被污染值 → ds 下溢为 0(abort 第一支);
3. **`time_end=2^-12` 是第一个 hermite 块步** —— **修正:不是该对第一次 AR 积分**。诊断 print 显示此前调用健康完成(入口 gt=9.41e-13=|U|/κ、ds 已被控制器压到 2.3e-16);崩溃发生在**重新成组后的新 integrateToTime 调用**(ds 由 `calcDsAndStepOption` 重新估为 2.79e-4)。

## 根因结论(2026-11-18 两 session 实证;第一 session 的"扰动 kick 粉碎规范"叙事已撤回 —— 崩溃时 npert=0 无扰动 kick,速度始终为轨道量级)

**全程 (npert, κ) 分布(插桩统计,共 259,028 次 integrateToTime 入口)**:npert=0/κ=5.03e13 占 243,357 次(孤立项,如预期 κ 恒大、无跳跃);npert=1/κ=1 占 15,669 次;**npert=0/κ=1 仅 1 次 —— 崩溃调用**。

**完整因果链**(崩溃组:N=2,m1=0.9/m2=0.1,semi=1e-3,ecc=0.9,P=1.987e-4):

1. **两个稳定的 κ 年代**:第三体在邻居表内(npert=1,距离<2.15)时走强度分支 `κ = max(1, κ_ref·pert_in/pert_out)`,ref=1e-30 → κ=1(配置本意),以新鲜 ds=2.79e-4 全速积分,链式规范 `gt_drift_inv_` 累积截断差至 `78.086 − 1.2e-11`(相对 1.3e-13,完全健康);第三体在表外时回退分支 `pert_out==0 → κ = timescale/period`,无扰动测量则 timescale 饱和于 timescale-max → κ = 1e10/1.987e-4 = 5.03e13。两个年代各自稳定,规范均健康。
2. **跳跃 = 列表成员转换跨界**:H4 邻居更新使第三体离开列表(距离>2.15),下一次 AR sync 重算 slowdown → 从强度分支切到回退分支 → κ 一个 sync 内 1 → 5.03e13。
3. **加性重标定暴露残差(致命步)**:`syncTreeSlowDownAndDs` 的 κ 重标定 `gt_drift_inv_ += gtk_new − gtk_old`(gtk_new = 78.086/5.03e13 = 1.55e-12,计算正确)减去 ~78.086 的公共部分后,**κ=1 年代积累、未经缩放的 −1.2e-11 残差成为新规范** → `gt_drift_inv_ = −1.05445e-11 < 0`(插桩实测)。规范本体 1.55e-12 被残差反超 7 倍且反号。
4. **之后**:每步 dt = ds/gt ≤ 0(时间倒流)→ negative-dt tripwire 减半 + restore,但 `gt_drift_inv_` 在 backup 内,restore 复活同一坏值 → 1042 次减半 → ds 下溢为 0 → abort 第一支。
5. **定量自洽**:崩溃条件 |U|/κ ≲ δ ⇒ κ ≳ 47/1.2e-11 ≈ 4e12 ⇒ ts ≳ 1e9,与实测阈值 ts∈(1e9,1e10] 精确吻合;默认 ts(=100→κ=5e5)时规范 9.4e-8 ≫ δ 不崩,亦吻合。反向转换(进列表,5e13→1)无害 —— 冻结年代 δ 绝对值 ~1e-25,重标定后仍微小。**只有"入冻结"方向 + 13 个量级跳幅才致病。**

**为何三条腿缺一不可**:ref 极小 → 可见年代 κ=1(分支对比度最大、全速年代 δ 最大);ts_max 极大 → 回退 κ 深至 |U|/κ < δ(阈值 ts≳1e9);邻居半径使第三体恰好在演化中进出列表 → 产生分支切换事件(始终在内:κ≡1 不崩;始终在外:κ≡5.03e13 不崩,直方图 243k 次佐证)。

**可选加固(未实施,仅备将来参考)**:回退分支 `pert_out==0` 补强度维度 —— 列表空但系统非孤立时用组 CM 的 Hermite 全力场测外部扰动(H4 `groupedCriterion` 已有配方 `calcPertFromForcePot(G, acc_cm, pot_cm)`,不依赖邻居表),κ_root = min(timescale/P, κ_ref·pert_in/pert_out_cm):ref=1e-30 时离表后 κ 仍为 1(符合配置语义),默认 ref 时 κ~13 量级,巨幅跳变从根上消失。代价:默认配置下根节点 κ 取值变化,需回归验证。

**触发矩阵补充(2026-11-18 实测,同 IC)**:nb1000+ts1e4/1e6/1e7/1e8/1e9 均存活(κ_on ≲ 5e9,规范 ≳ 1e-8 ≫ δ);nb1000+ts1e10+ref1e-30 崩(原配置);nb1000+ts1e10+默认ref(1e-6) 存活(可见年代 κ≈13,δ 缩至 ~1e-13,6% 扰动不反号);默认 nb(2.0)+ts1e10 存活(第三体始终不在列表 → κ≡5.03e13,无跳变)。阈值在 ts∈(1e9,1e10],与 κ≳4e12 定量预期一致。

**仓库状态澄清**:stock commit `018116f`(git worktree 干净构建)与 `~/bin/hermite`(11-04 构建)崩溃**逐位一致**(`gt_drift_inv=-1.05445e-11`,step 序列相同)——与未提交的 peri-guard 改动无关(默认关闭,hermite.cxx 无对应 CLI)。修复 session 曾试三种 gauge 层方案(循环顶无条件 rebase、乘性缩放、大跳变门控硬重同步)均实现后按用户判断撤回,工作区已恢复原状。

## 安全参数指引(本 BUG 的配置侧结论)

三条同时满足才触发:① `--slowdown-ref` 远小于目标强度比(可见年代 κ≈1);② `--slowdown-timescale-max` 使 κ_on = ts_max/P ≳ 4e12(即 ts_max ≳ 1e9·(P/2e-4),规范被压到全速年代链式残差 ~1e-11·(|U|/47) 以下);③ 邻居半径使环境天体在演化中进出列表(产生分支切换)。避免任一条即可:ts_max/min(P) 保持 ≲ 1e11–1e12,或邻居半径足够覆盖环境影响天体(不发生成员转换),或不把 ref 压到远低于实际强度比。

调查产物(临时,/tmp,重启即失):`/tmp/neggt/{run,diag,stock}.err`(含 AR_COLLECT_DS_MODIFY_INFO 序列与 DIAG2 每子步规范演变)。

## 崩溃点源码锚点

`src/AR/symplectic_integrator.h:3465`(`integrateToTime`,定义于 :2910)。中止条件:
```cpp
if (!(ds[ds_switch] > 0.0)
    ||(gt_drift_inv_pred > 0.0 && ds[ds_switch]/gt_drift_inv_pred < dt_step_floor))
```
注意:**第二支只在 `gt_drift_inv_pred > 0` 时判定**,而本例走的是第一支(ds 减半到 0)。上方 `AR_SLOWDOWN_TREE` 分支的"degenerate sd-energy gauge 修复"路径条件是
`ekin_sd_ - etot_sd_ref_ < 1e-6*(-epot_sd_)` —— **负号(而非数值退化)的情形不被该修复覆盖**,可能是漏网情形之一。

## 触发矩阵(2026-11-17/18 实测)

- **触发**: strict H4 = `--r-neighbor-over-group 1000`(第三体演化中进出列表)+ `--slowdown-ref 1e-30`(可见年代 κ=1;表外年代走回退分支 κ=5.03e13,与 ref 无关):
  EO9 T∈{1e-8, 1e-7, 1e-6, 3e-6, 1e-5}、EO5 T∈{1e-8, 1e-7}(部分含 S128),共 12 run;
- **不触发**: 同 IC 默认配置(邻居不可见 + 默认 slowdown)全部完成;BTLogH(链)任何配置完成;
- 另一次相关崩溃: `bbt.s1.M3.T1e-06` 以 nb1000 + 默认 slowdown-ref 在 t>1 core dump(见 python 仓 NOTES 2026-11-17)—— 可能同族(修复 session 以假定参数复现未成功,原参数待查)。

## 复现

```bash
cd ~/localdata/SDAR_BLogH/trisb_scan
cp tide.T1e-07.EO9 /tmp/repro_eo9
~/bin/hermite --r-group 0.002149 --r-neighbor-over-group 1000 --dt-max-power 12 \
  --ds-scale 0.5 -e 1e-4 --slowdown-ref 1e-30 --slowdown-timescale-max 1e10 \
  -o 2 -t 100 /tmp/repro_eo9
# 期望: 数秒内 stderr 打出上述 Error 并 abort()
```

## 仓库状态警告(已澄清,见"根因结论")

`~/code/SDAR` 的未提交修改(`src/AR/symplectic_integrator.h` 为 M)是 peri-guard 特性,默认关闭,与本案无关;stock commit 复现已确认。未跟踪调查文档 `docs/etot-sd-ref-tracking-corruption-plan.md` 的 Finding 4/7(sd 能量参考跟踪污染)与本根因**无关**(本例 etot_ref 记账健康,病在 TTL 规范)。

## 原建议排查步骤(已被"根因结论"取代,留档)

1. `calcGTDriftInv` 在第一步的参数 `ekin - etot_ref`(及 SLOWDOWN_TREE 分支的 `ekin_sd_ - etot_sd_ref_`)符号:**扰动粒子的势能是否进入了 etot_ref 使参数变负**?(扰动可见=nb1000 是触发条件之一,而链/默认配置不触发,指向扰动进入参考的方式)
2. 负 `gt_drift_inv` 时循环为何不早停/报规范错误,而是把 ds 减半到 0 —— 在 `gt_drift_inv_pred <= 0` 时加显式诊断或规范修复(现有 degenerate-gauge 修复只覆盖数值退化分支);
3. 复跑触发矩阵里的 12 个 IC,确认修复后行为;对照 `bbt.s1.M3.T1e-06` 的 nb1000 崩溃是否同根。

## 2026-11-18 重要更新:崩溃链已追到 pert_out=0 -> kappa=CAP

κ 审计发现:崩溃的 11 个 run 的 sd 因子 = 5e13(=1e10/P_in,时间尺度帽),即 `calcSlowDownFactor`
走了 `if (pert_out==0.0) kappa_org_ = kappa_max_;` 分支 —— **nb1000 时扰动者仍在邻居球外**
(B/F T0=1e-8: q=4.2 > r_nb~1.8-2.1;EO9 远心点 37 > 2.15),**该分支无视 --slowdown-ref 直接给 κ=帽**,
AR 被要求拉伸 5e13 倍 → ds 坍缩 abort。负 gt_drift_inv 可能是巨 κ 下的伴生症状而非独立 bug。
排查重点转移:① pert_out=0 分支是否应在有邻居配置时直接报错而非静默 κ=帽;② 巨 κ 下 gt_drift_inv
的符号推导;③ 邻居球进/出边界处 κ 跳变(1↔帽)的相位修正记账(BT ref=1e-10 下 EO9 的近心 de 尖峰
3.7e-8 即此代价,κ≡1 判决 run 证明交会本身干净)。规避方案(已用于全量重扫):nb 因子 1e5(全轨道
可见)+ ref 1e-60(κ≡1)+ n-step-max 1e8。

## 影响(修复前如何解读现有数据)

- strict H4 在这些格上**没有数据**(分析管道已加窗口守卫自动跳过,见 python 仓 `SDAR_blogh_method_NOTES.md` 2026-11-18);
- **报告人补充(2026-11-18 定性)**:崩溃成因已定性为病态参数组合(代码不改)——"slowdown 是 H4 积分深层级的前提"这一表述基于这些崩溃,**需撤回**;strict 扫描需以安全参数组合(见"安全参数指引")重跑后再下结论;BTLogH 侧结论不受影响。
