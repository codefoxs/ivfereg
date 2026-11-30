# ivfereg

Stata 命令：高维固定效应 IV 回归。用 [fereg](https://github.com/johannes-schmieder/fereg) 吸收固定效应，用 `ivreg2` 给出与 `ivreghdfe` 完全一致的系数、标准误和全部诊断统计量，并按 [ivreghdfe2](https://github.com/codefoxs/ivreghdfe2) 的方法报告常数项、保存两阶段结果。

> 原型版本 0.1.0。

## 用法

```stata
ivfereg ln_wage age tenure (ttl_exp = hours union), absorb(idcode year) cluster(idcode) store(m)
esttab m_first m_second
```

依赖：`fereg`（≥0.5.0）、`ivreg2`、`ranktest`。比对测试还需要 `ivreghdfe`、`ivreghdfe2`、`reghdfe`。

## 实现

1. 每个变量用 `fereg v, absorb() residuals()` 去均值；第一次调用带权重与聚类变量，确定剔除单例后的样本和吸收自由度（含嵌套于聚类的固定效应），与 reghdfe 口径一致。
2. 在去均值数据上运行 `ivreg2 ..., noconstant small sdofminus(df_a)`，即 `ivreghdfe` 的内部做法；斜率、VCE 和诊断统计量都取自这一步。
3. 加回样本均值后带常数再跑一次 `ivreg2`（跳过识别检验以提速），核验斜率一致、方差比为常数，用该比例校正 `_cons` 行。
4. 第一阶段用 `fereg` 估计并可保存。

## 验证

`tests/test_ivfereg.do`（webuse nlswork）对比 `ivreghdfe2`／`ivreghdfe`：五种 VCE、aw/pw/fw 权重、LIML、GMM2S、两个内生变量、`noconstant`、时间序列算子、三组固定效应、残差与第一阶段，共 50 项，`e(b)`、`e(V)` 与全部标量的最大相对差在 1e-8 以内，全部通过。

## 速度

本机模拟数据，`cluster(firm)`、`tolerance(1e-10)`，单位秒：

| 数据 | ivreghdfe | ivreghdfe2 | ivfereg |
|---|---:|---:|---:|
| 100 万观测，absorb(firm year) | 7.2 | 21.7 | 7.3 |
| 300 万观测，absorb(firm year ind#year) | 21.0 | 103.0 | 25.7 |

比 `ivreghdfe2` 快 3–4 倍，与 `ivreghdfe` 相当。瓶颈在 `ivreg2` 本身（300 万观测时约占 70%），fereg 只加速了去均值部分。

## 限制

- 不支持 `partial()` 和因子变量。
- `gmm2s`／`cue` 且固定效应嵌套于聚类变量时常数项不可识别，此时不报告 `_cons`，结果与 `ivreghdfe` 相同（`ivreghdfe2` 在此情形报错 r(506)）。
- 使用 `bw()`／`kernel()` 时，保存的第一阶段改用 `vce(robust)`。
- 同名的 [leoliu0/fereg](https://github.com/leoliu0/fereg) 也提供 `fereg` 命令，本命令依赖的是 johannes-schmieder/fereg。
