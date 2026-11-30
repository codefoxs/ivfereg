# ivfereg

[English](README.md) | 简体中文 | [项目主页](https://codefoxs.github.io/ivfereg/)

Stata 高维固定效应 IV 回归命令（2SLS／LIML／GMM2S）。固定效应由
[`fereg`](https://github.com/johannes-schmieder/fereg) 的原生求解器吸收；系数、标准误和全部诊断统计量来自
`ivreg2`，与 `ivreghdfe` 完全一致；并像 [`ivreghdfe2`](https://github.com/codefoxs/ivreghdfe2)
一样报告常数项、保存两阶段估计结果。

> 原型版本 0.2.1（0.2.0 新增因子变量与 `partial()`；0.2.1 改为直接计算 `_cons`）。

## 安装

```stata
* 依赖
net install fereg, from("https://raw.githubusercontent.com/johannes-schmieder/fereg/v0.6.8/") replace
ssc install ivreg2, replace
ssc install ranktest, replace

* ivfereg
cap ado uninstall ivfereg
net install ivfereg, from("https://raw.githubusercontent.com/codefoxs/ivfereg/main/") replace
```

安装或更新 `fereg` 后需重启 Stata，以载入新的原生插件。

## 用法

```stata
webuse nlswork, clear
ivfereg ln_wage age tenure (ttl_exp = hours union), absorb(idcode year) ///
    cluster(idcode) store(m)
esttab m_first m_second
```

选项：`absorb()`（必填）、`cluster()`／`robust`／`vce()`、`small`、`liml`、`gmm2s`、
`bw()`／`kernel()`、权重 `aw fw pw`、`noconstant`、`first`、`store(name)`、`format()`、
`nosummary`、`residuals(newvar)`、`keepsingletons`，以及 `fereg` 求解器选项 `tolerance()`、
`iterate()`、`solver()`、`preconditioner()`、`threads()`、`dof()`。详见 `help ivfereg`。

## 与已有命令的比较

| | ivreg2 | ivreghdfe | ivreghdfe2 | **ivfereg** |
|---|---|---|---|---|
| 固定效应处理 | 虚拟变量或 `partial()` | reghdfe（Mata） | reghdfe（Mata） | **fereg（Rust 插件）** |
| ivreg2 全套诊断（KP、CD、Hansen J 等） | ✓ | ✓ | ✓ | ✓（与 ivreghdfe 相同） |
| 吸收固定效应后报告常数项 | – | ✗ | ✓ | ✓ |
| 保存第一阶段估计结果 | ✗ | ✗ | ✓ | ✓ |
| 结果摘要（第一阶段、弱工具、J 检验） | ✗ | ✗ | ✓ | ✓ |
| 剔除单例、嵌套固定效应自由度 | – | ✓ | ✓ | ✓（fereg，计数相同） |
| `gmm2s` 且固定效应嵌套于聚类 | – | ✓（无 `_cons`） | ✗ r(506) | ✓（无 `_cons`，同 ivreghdfe） |
| 因子变量（`i.`、`c.#c.`、`ib3.`） | ✓ | ✓ | ✗ | ✓ |
| `partial()` | ✓ | ✓ | ✗ | ✓（结果同 ivreghdfe） |

### 速度

模拟数据，`cluster(firm)`、`tolerance(1e-10)`，单位秒；同一台 Windows 电脑，fereg 0.6.8、14 线程：

| 数据 | ivreg2（虚拟变量） | ivreghdfe | ivreghdfe2 | ivfereg |
|---|---:|---:|---:|---:|
| 5 万观测、500 企业，`absorb(firm year)` | 14.80 | 0.32 | 1.18 | 0.42 |
| 100 万观测、5 万企业，`absorb(firm year)` | – | 5.29 | 20.09 | 6.27 |
| 300 万观测、20 万企业，`absorb(firm year ind#year)` | – | 23.39 | 108.97 | **23.04** |
| 500 万观测、员工—企业面板，`absorb(worker firm year)` | – | 72.09 | 290.90 | **24.70** |

取两次运行的较快一次（ivreghdfe2 只跑一次；ivreg2 一列来自更早的一次运行）。前三组的企业随机分配，固定效应很容易吸收（100 万观测时 reghdfe 迭代 5 次即收敛）。最后一组是难算的情形：50 万名员工观测 10 年，每年以 0.1 的概率换到 5 万家企业中的随机一家，员工与企业之间联系稀疏，reghdfe 需要迭代 38 次。四个命令给出的系数和标准误相同。这台电脑上同一命令前后两次的耗时可相差 10–20%。

`ivfereg` 比 `ivreghdfe2` 快 3–12 倍，同时给出同样的附加结果（`_cons`、保存的第一阶段）。与 `ivreghdfe` 相比，
快慢取决于固定效应是否难吸收。容易吸收时两者基本持平：300 万观测时吸收固定效应用 6.1 秒（共 23.0 秒），其余时间花在
`ivreg2` 计算 VCE 与诊断统计量上，这部分 `ivreghdfe` 同样要做。难吸收时 fereg 的 Rust 求解器优势明显：员工—企业面板上
吸收只用 6.7 秒（共 24.7 秒），`ivfereg` 比 `ivreghdfe`（72.1 秒）快 2.9 倍。0.2.1 起常数项不再需要第二次 `ivreg2`，100 万观测时约省 1 秒（同一会话交替对比：7.4–7.7 秒 → 6.3–6.8 秒）。

## 实现

1. 每个变量用 `fereg v, absorb() residuals()` 去掉固定效应。第一次调用带权重与聚类变量，确定剔除单例后的样本，
   并按 reghdfe 口径计算吸收自由度（含嵌套于聚类的固定效应）。
2. 在去均值数据上运行 `ivreg2 ..., noconstant small sdofminus(df_a)`，即 `ivreghdfe` 的内部做法；
   系数、VCE 和全部诊断统计量都取自这一步。
3. `_cons` = ȳ − x̄′b。2SLS／IV 且 VCE 为无调整、robust、单向或双向聚类时，在 Mata 中用参照回归的残差直接计算其夹心方差
   （`e(consmethod)` = `direct`）；其余情形（LIML、GMM、核／HAC VCE、三个及以上聚类变量）加回样本均值、带常数再跑一次 `ivreg2`
   （`augmented`，即 `ivreghdfe2` 的方法）。两种做法都核验斜率不变、与参照回归的方差比为同一常数，再用该比例校正 `_cons` 行。
4. 第一阶段用 `fereg` 逐个估计，可保存。

## 验证

`tests/test_ivfereg.do`（webuse nlswork）对比 `ivfereg` 与 `ivreghdfe2`／`ivreghdfe`：五种 VCE
（无调整、robust、单向与双向聚类）、aw/pw/fw 权重、LIML、GMM2S、两个内生变量、`noconstant`、时间序列算子、
三组固定效应、残差与第一阶段；另与 `ivreghdfe` 对比因子变量（交互项、基准水平、因子工具变量、内生交互项、与固定效应共线的水平）
及 cluster、robust、GMM2S、LIML、aweight 下的 `partial()`。`e(b)`、`e(V)` 与全部标量共 85 项检查，最大相对差均低于 1e-8
（0.1.0 的 50 项在 fereg 0.5.0 与 0.6.8 下均通过，完整套件在 0.6.8 下通过）。

## 说明

- 已逐条核对 `fereg` 的未关闭 issue。绝大多数涉及 PPML 分离（`feppml`），`ivfereg` 不使用。fereg issue #29
  所述 OLS 聚类变量名大小写问题在 0.5.0 与 0.6.8 中均未复现（`cluster(IDcode)` 及同名小写变量都得到正确的聚类数）。
- 使用 `bw()`／`kernel()` 时，保存的第一阶段改用 `vce(robust)`（`fereg` 无 HAC 选项），第二阶段不受影响。
- [leoliu0/fereg](https://github.com/leoliu0/fereg) 也会安装名为 `fereg` 的命令；`ivfereg` 依赖的是
  johannes-schmieder/fereg。
- 与固定效应共线的因子水平（如 `absorb(idcode)` 下的 `i.race`）报告为省略（`2o.race`）。`ivreghdfe` 保留这些几乎无变异的列，
  可能导致条件数极大、Hansen J 缺失。
- 使用 `partial()` 时，`_cons` 随之被 partial 掉、不报告，与 `ivreghdfe` 一致。
- `_cons` 按 reghdfe 的约定计算（吸收固定效应的均值），不是结构参数。

## 许可

MIT
