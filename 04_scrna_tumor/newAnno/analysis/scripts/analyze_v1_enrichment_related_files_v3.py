"""
analyze_v1_enrichment_related_files_v3.py
=========================================
分析"还有哪些文件与作废的 Enrichment V1 相关"。

判据（可复核，不依赖文件名猜测）:
  * 引擎指纹 = 列 schema。
      偏倚手工引擎 v1: NES/ES + (NOM_p 或 FDR_q)      <- run_gsea_manual*.py / run_gsea_custom_senesc.py
      标准 gseapy    : NES/ES + NOM p-val + FDR q-val
      ORA            : Term + Adjusted P-value
  * 脚本层: 把换行折叠后判断每个 GSEA_manual 引用是落在 enrichment/ 还是 enrichment_v2/。
  * 图件层: 只取 save_fig()/savefig() 调用点的输出名, 去掉无法定位的通配模式。
  * 文档层: 提到已删除目录或已隔离图件名。

输出:
  results/tables/v1_enrichment_related_files_v3.csv
  results/reports/v1_enrichment_related_files_v3.md
"""
import csv
import re
from pathlib import Path

import pandas as pd

NR = Path(r"D:\wisp-sci\ScMice\newAnno")
S06 = NR / "stage06_malignant_subcluster"
SCR = S06 / "scripts"
TAB = NR / "results" / "tables"
REP = NR / "results" / "reports"
FIGDIRS = [NR / "figures", NR / "figures" / "enrichment", NR / "figures" / "enrichment_v2"]
DEPRECATED = NR / "figures" / "_deprecated_v1_manual"

V1_CSV_DELETED = S06 / "outputs" / "enrichment" / "GSEA_manual" / "all_GSEA_manual_results.csv"
V2_CSV_BIASED = S06 / "outputs" / "enrichment_v2" / "GSEA_manual" / "all_GSEA_manual_results.csv"
CUSTOM_CSV = S06 / "outputs" / "enrichment" / "custom_gmt" / "GSEA_custom_senescence.csv"

rows = []


def add(layer, cls, path, severity, evidence, action):
    rows.append(dict(layer=layer, cls=cls, path=path, severity=severity,
                     evidence=evidence, action=action))


# ───────────────────────── 1. 数据层: 按 schema 指纹分类 ─────────────────────────
def header_of(p):
    with open(p, newline="", encoding="utf-8", errors="replace") as f:
        return [h.lstrip("\ufeff").strip() for h in next(csv.reader(f))]


def engine_of(cols):
    hs = set(cols)
    if {"ES", "NES"} <= hs and ({"NOM_p", "FDR_q"} & hs):
        return "V1_MANUAL_SCHEMA"
    if {"ES", "NES"} <= hs and "NOM p-val" in hs:
        return "STANDARD_gseapy"
    if {"Term", "Adjusted P-value"} <= hs:
        return "ORA_gseapy"
    if "NES" in hs:
        return "OTHER_NES"
    return None


data_files = []
for p in NR.rglob("*"):
    if not p.is_file() or p.suffix.lower() not in (".csv", ".tsv"):
        continue
    sp = str(p.relative_to(NR)).replace("\\", "/")
    low = sp.lower()
    if not (("enrichment" in low) or ("gsea" in low) or ("_ora" in low)
            or low.startswith("results/tables")):
        continue
    if p.stat().st_size > 60_000_000:
        continue
    try:
        cols = header_of(p)
    except Exception:
        continue
    eng = engine_of(cols)
    if eng:
        data_files.append((sp, eng, p))

n_by_engine = {}
for sp, eng, p in data_files:
    n_by_engine[eng] = n_by_engine.get(eng, 0) + 1

for sp, eng, p in data_files:
    if eng != "V1_MANUAL_SCHEMA":
        continue
    d = pd.read_csv(p, low_memory=False)
    fdr = pd.to_numeric(d["FDR_q"], errors="coerce")
    nes = pd.to_numeric(d["NES"], errors="coerce")
    frac0 = float((fdr == 0).mean())
    mx = float(nes.abs().max())
    n_gt3 = int((nes.abs() > 3).sum())
    add("DATA", "V1_ENGINE_OUTPUT", sp,
        "HIGH" if frac0 > 0.5 else "MED",
        f"schema=NOM_p/FDR_q  frac(FDR_q==0)={frac0:.3f}  max|NES|={mx:.2f}  n|NES|>3={n_gt3}",
        "偏倚引擎产物(或本审计自身的正确复算表), 见报告说明")

add("DATA", "V1_ENGINE_OUTPUT_DELETED", str(V1_CSV_DELETED.relative_to(NR)).replace("\\", "/"),
    "INFO", "已在清理中硬删除", "无需动作")

# 本次审计新增的 v2 渲染脚本: 其产出图件不再算作 v1 产物
FIG_NEW_PRODUCERS = [NR / "analysis" / "scripts" / "gsea_senescence_curves_v2_render.py"]

# ───────────────────────── 2. 脚本层 ─────────────────────────
def classify_script(p):
    txt = p.read_text(encoding="utf-8", errors="replace")
    if "GSEA_manual" not in txt and "GSEA_custom_senescence" not in txt:
        return None
    flat = re.sub(r"\s*\n\s*", " ", txt)
    v1 = v2 = 0
    for m in re.finditer(r"GSEA_manual", flat):
        back = flat[max(0, m.start() - 400):m.start()]
        i = back.rfind("enrichment")
        seg = back[i:] if i >= 0 else back
        if "enrichment_v2" in seg:
            v2 += 1
        else:
            v1 += 1
    reads = bool(re.search(r"read_csv\([^)]{0,300}(GSEA_CSV|GSEA_manual|all_GSEA_manual)", txt, re.S))
    guarded = "GSEA_CSV.exists()" in txt
    reads_biased_v2 = bool(re.search(r"enrichment_v2[^\n]{0,120}GSEA_manual[^\n]{0,80}read_csv|"
                                     r"read_csv\([^)]{0,200}enrichment_v2", txt)
                          ) or (v2 > 0 and reads and p.name == "run_gsea_manual_v2.py")
    reads_custom = "GSEA_custom_senescence" in txt and "read_csv" in txt
    biased_engine = (p.name in ("run_gsea_manual.py", "run_gsea_manual_v2.py",
                                "run_gsea_custom_senesc.py")
                     or "np.mean(np.abs(null_es))" in txt)
    if biased_engine:
        cls, sev = "BIASED_ENGINE_DEF", "HIGH"
        ev = "内含偏倚引擎签名: nes=es/mean(|null_ES|)"
    elif reads_custom:
        cls, sev = "READS_BIASED_CUSTOM_CSV", "HIGH"
        ev = "读 custom_gmt/GSEA_custom_senescence.csv (偏倚引擎产物)"
    elif reads_biased_v2:
        cls, sev = "READS_BIASED_V2_CSV", "HIGH"
        ev = "读 enrichment_v2/GSEA_manual/all_GSEA_manual_results.csv (FDR 100% 为 0)"
    elif v1 and not v2 and reads and not guarded:
        cls, sev = "BROKEN_V1_READER", "HIGH"
        ev = f"未加保护地读已删除路径 (v1 ref={v1}) -> 现在会 FileNotFoundError"
    elif v1 and not v2 and guarded:
        cls, sev = "GUARDED_V1_READER", "MED"
        ev = f"读已删除路径但被 exists() 保护 -> 静默丢失 GSEA 面板 (v1 ref={v1})"
    elif v1 and not v2:
        cls, sev = "V1_REFERENCE_ONLY", "LOW"
        ev = f"仅文档/注释引用已删除路径, 未读入 (v1 ref={v1})"
    elif v2 and not v1:
        cls, sev = "V2_PATH_ONLY", "INFO"
        ev = f"仅引用 v2 路径 (v2 ref={v2})"
    else:
        cls, sev = "MIXED_REFERENCE", "MED"
        ev = f"同时引用 v1/v2 (v1={v1}, v2={v2})"
    return cls, sev, ev, reads, guarded, v1, v2


script_rows = []
for p in sorted(list(NR.glob("stage0*/*/scripts/*.py")) + list(NR.glob("stage0*/scripts/*.py"))
                + list(NR.glob("scripts/*.py"))):
    if "analysis" in p.parts or "_deprecated" in str(p):
        continue
    if p.is_file():
        r = classify_script(p)
        if r:
            script_rows.append((p, r))

CONTAMINATED = {"BROKEN_V1_READER", "GUARDED_V1_READER", "READS_BIASED_V2_CSV",
                "READS_BIASED_CUSTOM_CSV", "MIXED_REFERENCE"}
cont_names = []
for p, (cls, sev, ev, *_rest) in script_rows:
    add("SCRIPT", cls, str(p.relative_to(NR)).replace("\\", "/"), sev, ev,
        "改指 v2 标准结果后重跑" if sev in ("HIGH", "MED") else "-")
    if cls in CONTAMINATED:
        cont_names.append(p.name)

# ───────────────────────── 3. 图件层 ─────────────────────────
live = {}
for d in FIGDIRS:
    if d.is_dir():
        for f in d.glob("*.png"):
            live[f.name] = str(f.relative_to(NR)).replace("\\", "/")

DEGENERATE = re.compile(r"^[\*\.\s,\)\(]+$")


def save_patterns(txt):
    pats = set()
    for m in re.finditer(r"save(?:_fig)?\(\s*[\w\.\[\]]+\s*,\s*(.+?)\)\s*$", txt, re.M):
        for s in re.findall(r"['\"]([^'\"]+)['\"]", m.group(1)):
            pats.add(re.sub(r"\{[^}]*\}", "*", s))
    for m in re.finditer(r"savefig\((.+?)\)\s*$", txt, re.M):
        for s in re.findall(r"['\"]([^'\"]+)['\"]", m.group(1)):
            if s.endswith((".png", ".pdf")):
                pats.add(re.sub(r"\{[^}]*\}", "*", s))
    # 丢掉无法定位的通配模式 (纯符号, 泛 .png, 或 f-string 残留的括号/方括号)
    return {p for p in pats
            if not DEGENERATE.match(p) and len(p) > 4
            and not re.search(r"[()\[\]{}]", p)}


fig_layer = []
for p, (cls, sev, ev, *_rest) in script_rows:
    if cls not in CONTAMINATED:
        continue
    pats = save_patterns(p.read_text(encoding="utf-8", errors="replace"))
    # 与文件名主干比较 (存活文件名带 .png, 否则 `x_*_combo` 这类带字面后缀的模式无法匹配)
    hits = sorted(n for n in live
                  if any(re.fullmatch(re.escape(x).replace(r"\*", ".*"), Path(n).stem)
                         for x in pats))
    if pats and hits:
        for n in hits:
            fig_layer.append((n, live[n], p.name, cls))
    elif pats:
        fig_layer.append(("-", f"模式 {sorted(pats)} 未命中当前存活图件", p.name, cls))

# 已被 v2 重绘的图件: 由本次审计的新渲染脚本产出, 不再算作 v1 产物
V2_REDRAWN = set()
for np_ in FIG_NEW_PRODUCERS:
    if np_.exists():
        pats = save_patterns(np_.read_text(encoding="utf-8", errors="replace"))
        V2_REDRAWN |= {Path(n).stem for n in live
                       if any(re.fullmatch(re.escape(x).replace(r"\*", ".*"), Path(n).stem)
                              for x in pats)}

# 控制流核对结论 (人工审计, 见报告 §3): 这些存活图件只消费 ORA 数据源,
# 读取偏倚 CSV 的代码位于其后 / 被 exists() 跳过, 故图面内容不含 v1 GSEA 数值.
ORA_ONLY = {
    "summary_bubble_top3_": "figure_enrichment_all_v4.py L127 保存 ORA 面板; GSEA 块 L135 被 exists() 跳过",
    "stage03_enrichment_dotplot": "figure_enrichment_all_v4.py L265; 数据源为 stage03 CSV, 与 GSEA 无关",
    "figureya318_ORA_": "figure_figureya318_adapted.py: 图名即 ORA; GSEA 走 figureya318_GSEA_*_V1 (已隔离)",
    "37_outflow_kegg_ora_v3": "figure_outflow_enrich_v3.py L157, 在 GSEA 读取 (L231) 之前保存",
    "38_outflow_kegg_merged_v3": "figure_outflow_enrich_v3.py L225, 在 GSEA 读取 (L231) 之前保存",
}

seen = set()
for n, path, producer, cls in fig_layer:
    key = (n, producer)
    if key in seen:
        continue
    seen.add(key)
    stem = Path(path).stem if path.endswith(".png") else ""
    if stem in V2_REDRAWN:
        add("FIGURE", "REGENERATED_BY_V2_PRODUCER", path, "INFO",
            f"v1 产出脚本为 {producer} ({cls}), 但本图已由 gsea_senescence_curves_v2_render.py 用 v2 标准结果重绘",
            "无需处理; 保留重绘版本")
        continue
    note = next((v for k, v in ORA_ONLY.items() if stem.startswith(k)), None)
    if note:
        add("FIGURE", "LIVE_ORA_FIG_FROM_BROKEN_SCRIPT", path, "LOW",
            f"{note}; 但脚本 {producer} ({cls}) 已无法运行", "把脚本数据源改指标准结果后重生成")
    elif n != "-":
        add("FIGURE", "LIVE_FIG_NEEDS_REVIEW", path,
            "HIGH" if cls in ("READS_BIASED_CUSTOM_CSV", "READS_BIASED_V2_CSV") else "MED",
            f"产出脚本 {producer} 属于 {cls}", "用 v2 标准结果重绘后替换")
    else:
        add("FIGURE", "PRODUCER_NO_LIVE_FIGURE", path, "LOW",
            f"产出脚本 {producer} ({cls}); 其图件已全部隔离或删除", "重做时重新生成")

for f in sorted(list(DEPRECATED.glob("*.png")) + list(DEPRECATED.glob("*.pdf"))):
    add("FIGURE", "ISOLATED_V1_DEPRECATED", str(f.relative_to(NR)).replace("\\", "/"),
        "LOW", "已隔离, 待重做", "重做后移回 figures/enrichment/")

# ───────────────────────── 4. 文档层 ─────────────────────────
dep_stems = [f.stem for f in list(DEPRECATED.glob("*.png")) + list(DEPRECATED.glob("*.pdf"))]
for p in sorted(NR.rglob("*.md")):
    if "_deprecated" in str(p):
        continue
    txt = p.read_text(encoding="utf-8", errors="replace")
    if p.name == "v1_enrichment_related_files_v3.md":   # 本报告自身
        continue
    hits = []
    if "GSEA_manual" in txt:
        hits.append("提到 GSEA_manual")
    if str(V1_CSV_DELETED.name) in txt:
        hits.append("提到已删除的 all_GSEA_manual_results.csv")
    n_dep = sum(1 for s in dep_stems if s and s in txt)
    if n_dep:
        hits.append(f"提到 {n_dep} 个已隔离图件名")
    if hits:
        add("DOC", "V1_REFERENCE_IN_DOC", str(p.relative_to(NR)).replace("\\", "/"),
            "LOW" if "reports/" in str(p) or "analysis" not in str(p) else "INFO",
            "; ".join(hits), "按需更新表述")

# ───────────────────────── 输出 ─────────────────────────
TAB.mkdir(parents=True, exist_ok=True)
out = TAB / "v1_enrichment_related_files_v3.csv"
df = pd.DataFrame(rows)
df.to_csv(out, index=False, encoding="utf-8-sig")

print(f"数据层引擎分布: {n_by_engine}")
print(f"\nCSV -> {out}  ({len(df)} rows)")
print(df.groupby(["layer", "cls"]).size().to_string())

# ── 报告 ──
R = []
R.append("# 与作废 Enrichment V1 相关文件的分析 (v3)\n")
R.append(f"输入: `newAnno` 全树只读扫描。表格: `results/tables/{out.name}`\n")
R.append("\n## 0. 结论摘要\n")
R.append("| 层 | 类 | 数量 |")
R.append("|---|---|---|")
for (l, c), n in df.groupby(["layer", "cls"]).size().items():
    R.append(f"| {l} | `{c}` | {n} |")
R.append("\n## 1. 数据层: 引擎指纹\n")
R.append(f"按列 schema 分类（与文件名无关），本次扫描覆盖 {sum(n_by_engine.values())} 个富集家族表格：\n")
R.append("| schema | 数量 | 含义 |")
R.append("|---|---|---|")
R.append(f"| `V1_MANUAL_SCHEMA` (NOM_p/FDR_q) | {n_by_engine.get('V1_MANUAL_SCHEMA', 0)} | 偏倚手工引擎 |")
R.append(f"| `STANDARD_gseapy` (NOM p-val) | {n_by_engine.get('STANDARD_gseapy', 0)} | gseapy prerank/ORA, 干净 |")
R.append(f"| `ORA_gseapy` | {n_by_engine.get('ORA_gseapy', 0)} | ORA, 干净 |")
R.append(f"| `OTHER_NES` | {n_by_engine.get('OTHER_NES', 0)} | fgsea 等独立实现 |")
R.append("\n`V1_MANUAL_SCHEMA` 明细见 CSV。**关键：偏倚引擎不止一处**——"
         "`outputs/enrichment/custom_gmt/GSEA_custom_senescence.csv` 是清理后残留的第二份偏倚产物。\n")
R.append("\n## 2. 脚本层\n")
for c in ("BROKEN_V1_READER", "GUARDED_V1_READER", "READS_BIASED_CUSTOM_CSV",
          "BIASED_ENGINE_DEF", "V1_REFERENCE_ONLY", "MIXED_REFERENCE"):
    sub = df[(df.layer == "SCRIPT") & (df.cls == c)]
    if len(sub) == 0:
        continue
    R.append(f"\n### `{c}` ({len(sub)})\n")
    for _, r in sub.iterrows():
        R.append(f"- `{r['path']}` — {r['evidence']}")
R.append("\n## 3. 图件层\n")
R.append(f"\n### 本图件承载 v1 GSEA 数值 (需重绘) ({len(df[(df.layer=='FIGURE') & (df.cls=='LIVE_FIG_NEEDS_REVIEW')])})\n")
for _, r in df[(df.layer == "FIGURE") & (df.cls == "LIVE_FIG_NEEDS_REVIEW")].iterrows():
    R.append(f"- `{r['path']}` — {r['evidence']}")
R.append(f"\n### 存活但只含 ORA 面板、脚本已损坏 ({len(df[(df.layer=='FIGURE') & (df.cls=='LIVE_ORA_FIG_FROM_BROKEN_SCRIPT')])})\n")
R.append("这些图件的数值来自 ORA 结果 (干净)，但其产出脚本同时读取已删除的偏倚 CSV，"
         "现已无法运行。图面内容无需重做，脚本需重新指向标准结果。\n")
for _, r in df[(df.layer == "FIGURE") & (df.cls == "LIVE_ORA_FIG_FROM_BROKEN_SCRIPT")].iterrows():
    R.append(f"- `{r['path']}` — {r['evidence']}")
R.append(f"\n### 已由 v2 结果重绘 ({len(df[(df.layer=='FIGURE') & (df.cls=='REGENERATED_BY_V2_PRODUCER')])})\n")
for _, r in df[(df.layer == "FIGURE") & (df.cls == "REGENERATED_BY_V2_PRODUCER")].iterrows():
    R.append(f"- `{r['path']}` — {r['evidence']}")
R.append(f"\n### 产出脚本的图件已全部隔离/删除 ({len(df[(df.layer=='FIGURE') & (df.cls=='PRODUCER_NO_LIVE_FIGURE')])})\n")
for _, r in df[(df.layer == "FIGURE") & (df.cls == "PRODUCER_NO_LIVE_FIGURE")].iterrows():
    R.append(f"- `{r['evidence']}`")
R.append(f"\n### 已隔离待重做 ({len(df[(df.layer=='FIGURE') & (df.cls=='ISOLATED_V1_DEPRECATED')])})\n")
R.append("见 `figures/_deprecated_v1_manual/README.md`。\n")

R.append("\n## 4. 控制流核对: 为什么存活 ORA 图件不受污染\n")
R.append("对 4 个受污染产出脚本逐行核对数据依赖，确认偏倚 CSV 的读取位置在其 ORA 面板保存之后或被跳过：\n")
R.append("| 脚本 | 偏倚 CSV 读取 | 存活的 ORA 保存点 | 判定 |")
R.append("|---|---|---|---|")
R.append("| `figure_enrichment_all_v4.py` | L135 `if GSEA_CSV.exists():` | L127 `summary_bubble_top3_{db}`；L265 `stage03_enrichment_dotplot` | GSEA 块整段跳过，ORA 面板不受影响 |")
R.append("| `figure_figureya318_adapted.py` | L205 模块级（未加保护） | L198 `figureya318_{name}_V1`，由 L222 的 ORA 表驱动 | 图名即 ORA；GSEA 走 `figureya318_GSEA_*_V1`（已隔离） |")
R.append("| `figure_outflow_enrich_v3.py` | L231 模块级（未加保护） | L157 `37_outflow_kegg_ora_v3`；L225 `38_outflow_kegg_merged_v3` | 两个 ORA 保存点均在 L231 之前 |")
R.append("| `figure_sc_senescence_lollipop_candidates_v3.py` | 读 `custom_gmt/GSEA_custom_senescence.csv`（偏倚产物） | 无 | 其 candA/candB/candC 图件已全部隔离 |")
R.append("\n因此：**当前 `figures/enrichment` 与 `figures/enrichment_v2` 中没有承载 v1 偏倚 GSEA 数值的存活图件。**\n")

R.append("\n## 5. 已完成的曲线重做\n")
R.append("`gsea_curve_senescence_{SC8,SC12}_{Cellular,p53,Reactive,Senescence-Associated,combo}.png` 共 10 张，"
         "已由 `analysis/scripts/gsea_senescence_curves_v2_{compute,render}.py` 重绘：\n")
R.append("- 排名 = 全基因组 wilcoxon logFC（`rank_genes_groups_df` 默认按 wilcoxon 统计量排序，"
         "**必须先按 logfoldchanges 降序重排**才能与 gseapy 内部顺序一致——否则命中位置与底部面板错位）；")
R.append("- 曲线取自 `gseapy Prerank.results[term]['RES']`，与同一运行的 NES/FDR 同源；1000 次置换、seed=42；")
R.append("- 小鼠 GMT 取自 `outputs/enrichment_v2/_mouse_gmt/`；命中集与 GMT 重合率 100%。")

R.append("\n## 6. 建议动作\n")
R.append("| 优先级 | 对象 | 动作 |")
R.append("|---|---|---|")
R.append("| 高 | `run_gsea_custom_senesc.py` + `custom_gmt/GSEA_custom_senescence.csv` | 第二份偏倚引擎及其产物，建议按 v1 同样口径硬删；若需该结果，用 v2 标准流程重算 |")
R.append("| 高 | `enrichment_v2/GSEA_manual/all_GSEA_manual_results.csv` | 存留在 v2 目录的偏倚产物（FDR q 100% 为 0），建议删除，避免被后续脚本误用 |")
R.append("| 中 | 25 个 `BROKEN_V1_READER` | 多数是 `check_*`/`verify_*` 一次性诊断脚本，建议随其诊断结论一并删除；保留者需改指 v2 标准结果 |")
R.append("| 中 | 4 个 `GUARDED_V1_READER` | 把数据源指向标准结果，恢复被静默丢弃的 GSEA 面板 |")
R.append("| 中 | 44 张隔离图件 | 按报告 §5 口径重做后移回 `figures/enrichment/` |")
R.append(f"| 低 | {len(df[df.layer == 'DOC'])} 个文档 | 更新仍描述 `GSEA_manual` 的表述 |")


(REP / "v1_enrichment_related_files_v3.md").write_text("\n".join(R), encoding="utf-8")
print(f"报告 -> {REP / 'v1_enrichment_related_files_v3.md'}")
print("DONE")
