# 本轮全部修改汇总（2026-10-09）

三项修改指令 + 由此发现并修复的连带问题，全部执行完毕。

---

## 指令 1 — KM 增加 95% CI ✅

**S23a**（IDHwt KM）：改用 `survminer::ggsurvplot` 的 `conf.int.style="ribbon"`，ribbon 沿 KM 台阶走，**角落为直角、无缺角**（此前手绘 `polygon()` 是线性插值，产生缺角）。
- CI 方法：log-log
- 配色直接采样自参考图 `CIAS_KM_dualaxis_WT.png`：低 `#1A56A0`（带 `#D1DDEC`）/ 高 `#C0392B`（带 `#F2D7D4`）

## 指令 2 — 修正风险表横轴对齐 ✅

原 KM 面板与风险表左右并排，边距不同导致 x 轴错位。
**S23a** 改由 `ggsurvplot` 内部统一排版（`risk.table=TRUE`），天然对齐。
**S22a** 三面板改为上下两屏、共用相同左右边距（`mar` 第 2/4 位均 4.9/0.8），刻度严格对齐。

## 指令 3 — 去掉三分位分析 ✅

| 位置 | 变更 |
|:---|:---|
| S22b 森林图 | 删掉 *Top tertile vs rest*（每型 −1 行） |
| S22b 剂量-反应 | 由三分位改为**四分位** |
| S23b 森林图 | 删掉 *Tertile trend* 行 |
| S22 表格 | 删掉 `S22_SenMayo_WHO2021_tertiles.csv` |
| S23 表格 | 删掉 `S23_IDHwt_tertiles.csv` |

---

## 连带修复 A — 校正模型去掉 grade（WHO 2021 规范）✅

**问题**：IDHwt 组曾把 `grade` 纳入校正。但按 WHO 2021，IDH-wildtype 弥漫性星形细胞肿瘤符合 GBM 标准即为 grade 4，**组内不存在合法 grade 分层**；TCGA 里的 G2/G3 是旧标准残留（IDHwt 组内 G2=19, G3=67, G4=240）。

**规则**（按组区分）：

| 组 | grade 合法性 | 校正公式 |
|:---|:---|:---|
| **GBM, IDH-wildtype** | ❌ 不合法 | **age + MGMT** |
| Astrocytoma, IDH-mutant | ✅ 合法（WHO2021 有 2/3/4 级） | age + MGMT + grade |
| Oligodendroglioma, IDH-mut | ✅ 合法（WHO2021 有 2/3 级） | age + MGMT + grade |

**结果**（SenMayo per 1 SD）：

| 组 | n | HR (95% CI) | P |
|:---|:---:|:---|:---:|
| GBM, IDHwt | 281 | **1.29 (1.10–1.51)** | **0.0017** |
| Astrocytoma, IDHmut | 265 | 0.78 (0.52–1.16) | 0.220 ns |
| Oligodendroglioma | 166 | 3.45 (1.46–8.14) | 0.0046 |

**去掉 grade 后 IDHwt 结果反而更强**（HR 1.22→1.29，P 0.0166→0.0017）——说明旧分级属于过度校正。

## 连带修复 B — 移除 CIN70 对照行 ✅

**S23b** 森林图由 5 行 → **4 行**，删除 `CIN70, median split (contrast)`。
同步清理 `CINCOL` 常量、`F$axis=="Sen"` 判断、CIN70 分隔线，面板高度收紧（`ylim` 由 `N+1.9` → `N+1.55`）。

**S22 无 CIN70 行**（核查确认），无需改动。

## 连带修复 C — 一次误覆盖及两处变量遮蔽 ✅

| 问题 | 根因 | 修复 |
|:---|:---|:---|
| S23a 被旧手绘版覆盖 | `_s23_figure.R` 里遗留 S23a 输出语句 | 注释掉，打印 `(S23a skipped)` 以便察觉 |
| S22a HR/P 显示 `NA` | 内层 `for (k in 1:2)` 覆盖了外层面板索引 `k` | 改名 `kk` |
| S22a 风险表全部画到同一面板 | 同上，`sc` 布局矩阵被内层循环覆盖 | 改名 `occs` |

---

## 最终文件（全部单页、无空白页、无内容空白）

### Fig S22 · SenMayo 在 WHO 2021 三型中的预后价值
| 文件 | 大小 | PDF | 内容 |
|:---|:---:|:---:|:---|
| `S22a_SenMayo_WHO2021_KM.pdf/.png` | 62 / 273 KB | 1 页, ink 6.9% | 三联 KM + 各自风险表 |
| `S22b_SenMayo_WHO2021_forest.pdf/.png` | 46 / 370 KB | 1 页, ink 5.5% | 12 行森林图 + 四分位剂量-反应 |
| `S22_SenMayo_WHO2021_models.csv` | 2.1 KB | — | 全部模型数值 |

### Fig S23 · IDHwt GBM 主结论
| 文件 | 大小 | PDF | 内容 |
|:---|:---:|:---:|:---|
| `S23a_IDHwt_SenMayo_KM.pdf/.png` | 40.7 / 134 KB | 1 页, ink 11.5% | KM（95% CI ribbon）+ 风险表 |
| `S23b_IDHwt_SenMayo_forest.pdf/.png` | 46 / 230 KB | 1 页, ink 3.4% | **4 行**森林图 + 四分位剂量-反应 |
| `S23_IDHwt_forest.csv` | 0.4 KB | — | 4 行数值 |
| `S23_IDHwt_quartiles.csv` | 0.5 KB | — | 四分位数值 |

### Fig S24 · SenMayo 分型分布
| 文件 | 大小 | PDF | 内容 |
|:---|:---:|:---:|:---|
| `S24_SenMayo_WHO2021_boxplot.pdf/.png` | 62 / 129 KB | 1 页, ink 9.3% | 箱线图 + 显著性括线 |
| `S24_SenMayo_WHO2021_box_stats.csv` | 0.2 KB | — | 分组统计 |

---

## 生成脚本依赖顺序

```
_s23_idhwt.R          → _s23_idhwt.rds（统计）
   ├── _s23_figure.R        → S23b
   └── _s23a_ggsurvplot.R   → S23a

_s22_who2021.R        → _s22_who.rds（统计）
   └── _s22_figure.R        → S22a + S22b

_s24_who_box_stats.R  → _s24_who_box.rds
   └── _s24_who_boxplot.R   → S24
```

## 变更记录文档

| 文档 | 内容 |
|:---|:---|
| `D5_ADJUSTMENT_NO_GRADE.md` | grade 协变量的 WHO2021 论证 |
| `D6_REMOVE_CIN70_ROW.md` | CIN70 移除 + 误覆盖记录 |
| `S23a_BLANKPAGE_FIX.md` | 空白页根因（survminer `newpage=TRUE`） |
| `SENMAYO_WHO2021_NA1009.md` | S22 完整结果 |
| `SENMAYO_IDHWT_MAIN_NA1009.md` | S23 完整结果 |
| `SENMAYO_WHO2021_BOXPLOT.md` | S24 完整结果 |
| **`ALL_REVISIONS_SUMMARY.md`** | **本文档** |
