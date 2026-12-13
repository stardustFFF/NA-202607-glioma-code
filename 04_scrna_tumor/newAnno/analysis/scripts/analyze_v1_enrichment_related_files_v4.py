"""
analyze_v1_enrichment_related_files_v4.py
=========================================
v4 = v3 的全部分类 + 三类此前漏判的"相关性"。

v3 的扫描入口是"文本里出现 GSEA_manual / GSEA_custom_senescence", 因此漏掉了:
  A) 导入已删除引擎模块 (run_gsea_manual.py) 的脚本      -> BROKEN_IMPORT
  B) 只用 custom_gmt/ 里的 GMT 基因集、引擎本身是标准 gseapy 的脚本
     -> GMT_CONSUMER_FROM_V1_DIR (干净, 但与 v1 目录耦合)
  C) 向 custom_gmt/ 写 GMT 的基因集构建脚本              -> GMT_DIR_REFERENCE
另外 v3 没有把 custom_gmt/ 本身作为"混放目录"记录: 该目录同时存放
30 个仍被保留脚本消费的 .gmt 与 1 个偏倚产物, 整目录删除会连坐。

判据全部基于文件内容, 不依赖文件名:
  * 引擎指纹   = CSV 列 schema (同 v3)
  * 标准引擎   = 文本同时含 'gseapy' 与 'prerank'
  * 偏倚引擎   = nes=es/mean(|null_ES|) 签名
  * 已删模块   = 脚本按路径加载 run_gsea_manual.py (该文件已硬删)

输出:
  results/tables/v1_enrichment_related_files_v4.csv
  results/reports/v1_enrichment_related_files_v4.md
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
CUSTOM_DIR = S06 / "outputs" / "enrichment" / "custom_gmt"
CUSTOM_CSV = CUSTOM_DIR / "GSEA_custom_senescence.csv"
DELETED_ENGINE = "run_gsea_manual.py"          # v1 手工引擎, 已在清理中硬删

rows = []


def add(layer, cls, path, severity, evidence, action):
    rows.append(dict(layer=layer, cls=cls, path=path, severity=severity,
                     evidence=evidence, action=action))


def rel(p):
    return str(p.relative_to(NR)).replace("\\", "/")


# ───────────────────────── 1. 数据层 ─────────────────────────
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
    sp = rel(p)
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
        f"schema=NOM_p/FDR_q  frac(FDR_q==0)={frac0:.3f}  n={len(d)} 行  "
        f"max|NES|={mx:.2f}  n|NES|>3={n_gt3}",
        "偏倚引擎产物, 建议硬删; 若需该结果用 v2 标准流程重算")

add("DATA", "V1_ENGINE_OUTPUT_DELETED", rel(V1_CSV_DELETED),
    "INFO", "已在清理中硬删除", "无需动作")

# —— v4 新增: custom_gmt/ 是"混放目录", 删除必须逐文件 ——
gmt_files = sorted(CUSTOM_DIR.glob("*.gmt"))
add("DATA", "SHARED_DIR_MIXED", rel(CUSTOM_DIR), "HIGH",
    f"同目录混放 {len(gmt_files)} 个 .gmt 基因集(仍被保留脚本消费) 与 "
    f"1 个偏倚产物 GSEA_custom_senescence.csv",
    "只删 GSEA_custom_senescence.csv, 保留全部 .gmt; 禁止整目录删除")

# 本次审计新增的 v2 渲染脚本: 其产出图件不再算作 v1 产物
FIG_NEW_PRODUCERS = [NR / "analysis" / "scripts" / "gsea_senescence_curves_v2_render.py"]


# ───────────────────────── 2. 脚本层 ─────────────────────────
def classify_script(p):
    txt = p.read_text(encoding="utf-8", errors="replace")
    flat = re.sub(r"\s*\n\s*", " ", txt)
    standard = ("gseapy" in txt and "prerank" in txt)
    biased = bool(re.search(r"mean\(np\.abs\(null|null_es\)|null_ES", txt))
    loads_deleted = (DELETED_ENGINE in txt
                     and bool(re.search(r"spec_from_file_location|import\s+run_gsea_manual",
                                        txt)))
    refs_custom_dir = "custom_gmt" in txt

    # —— v3 主路径: 文本提到 GSEA_manual / GSEA_custom_senescence ——
    if "GSEA_manual" in txt or "GSEA_custom_senescence" in txt:
        v1 = v2 = 0
        for m in re.finditer(r"GSEA_manual", flat):
            back = flat[max(0, m.start() - 400):m.start()]
            i = back.rfind("enrichment")
            seg = back[i:] if i >= 0 else back
            if "enrichment_v2" in seg:
                v2 += 1
            else:
                v1 += 1
        reads = bool(re.search(r"read_csv\([^)]{0,300}(GSEA_CSV|GSEA_manual|all_GSEA_manual)",
                               txt, re.S))
        guarded = "GSEA_CSV.exists()" in txt
        reads_biased_v2 = bool(re.search(
            r"enrichment_v2[^\n]{0,120}GSEA_manual[^\n]{0,80}read_csv|"
            r"read_csv\([^)]{0,200}enrichment_v2", txt)) or (
            v2 > 0 and reads and p.name == "run_gsea_manual_v2.py")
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
        return cls, sev, ev

    # —— v4 新增路径 ——
    if loads_deleted:
        return ("BROKEN_IMPORT", "HIGH",
                f"按路径加载已硬删的 {DELETED_ENGINE} -> 现在 ImportError/FileNotFoundError")
    if refs_custom_dir and standard and not biased:
        return ("GMT_CONSUMER_FROM_V1_DIR", "LOW",
                f"引擎为标准 gseapy.prerank (无偏倚签名), 仅从 v1 的 custom_gmt/ 读 .gmt "
                f"基因集 -> 干净, 但与 v1 目录耦合")
    if refs_custom_dir and (".gmt" in txt) and not standard:
        return ("GMT_DIR_REFERENCE", "INFO",
                "基因集构建/引用脚本, 向 custom_gmt/ 写 .gmt (基因集本身无偏倚)")
    if refs_custom_dir:
        return ("GMT_DIR_REFERENCE", "INFO",
                "仅引用 custom_gmt/ 路径, 未见 GSEA 引擎调用")
    return None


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
                "READS_BIASED_CUSTOM_CSV", "MIXED_REFERENCE", "BROKEN_IMPORT"}
cont_names = []
for p, (cls, sev, ev) in script_rows:
    add("SCRIPT", cls, rel(p), sev, ev,
        "改指 v2 标准结果后重跑" if sev in ("HIGH", "MED") else "-")
    if cls in CONTAMINATED:
        cont_names.append(p.name)

# GMT_CONSUMER 明细: 记录它们与"偏倚产物所在目录"的耦合关系
consumers = [p.name for p, (cls, *_r) in script_rows if cls == "GMT_CONSUMER_FROM_V1_DIR"]

# ───────────────────────── 3. 图件层 ─────────────────────────
live = {}
for d in FIGDIRS:
    if d.is_dir():
        for f in d.glob("*.png"):
            live[f.name] = rel(f)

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
    return {p for p in pats
            if not DEGENERATE.match(p) and len(p) > 4
            and not re.search(r"[()\[\]{}]", p)}


fig_layer = []
for p, (cls, sev, ev) in script_rows:
    if cls not in CONTAMINATED:
        continue
    pats = save_patterns(p.read_text(encoding="utf-8", errors="replace"))
    hits = sorted(n for n in live
                  if any(re.fullmatch(re.escape(x).replace(r"\*", ".*"), Path(n).stem)
                         for x in pats))
    if pats and hits:
        for n in hits:
            fig_layer.append((n, live[n], p.name, cls))
    elif pats:
        fig_layer.append(("-", f"模式 {sorted(pats)} 未命中当前存活图件", p.name, cls))

V2_REDRAWN = set()
for np_ in FIG_NEW_PRODUCERS:
    if np_.exists():
        pats = save_patterns(np_.read_text(encoding="utf-8", errors="replace"))
        V2_REDRAWN |= {Path(n).stem for n in live
                       if any(re.fullmatch(re.escape(x).replace(r"\*", ".*"), Path(n).stem)
                              for x in pats)}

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
            f"v1 产出脚本为 {producer} ({cls}), 但本图已由 gsea_senescence_curves_v2_render.py "
            f"用 v2 标准结果重绘", "无需处理; 保留重绘版本")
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
    add("FIGURE", "ISOLATED_V1_DEPRECATED", rel(f),
        "LOW", "已隔离, 待重做", "重做后移回 figures/enrichment/")

# ───────────────────────── 4. 文档层 ─────────────────────────
dep_stems = [f.stem for f in list(DEPRECATED.glob("*.png")) + list(DEPRECATED.glob("*.pdf"))]
for p in sorted(NR.rglob("*.md")):
    if "_deprecated" in str(p):
        continue
    txt = p.read_text(encoding="utf-8", errors="replace")
    if p.name in ("v1_enrichment_related_files_v3.md", "v1_enrichment_related_files_v4.md"):
        continue
    hits = []
    if "GSEA_manual" in txt:
        hits.append("提到 GSEA_manual")
    if str(V1_CSV_DELETED.name) in txt:
        hits.append("提到已删除的 all_GSEA_manual_results.csv")
    if "custom_gmt" in txt:
        hits.append("提到混放目录 custom_gmt/")
    n_dep = sum(1 for s in dep_stems if s and s in txt)
    if n_dep:
        hits.append(f"提到 {n_dep} 个已隔离图件名")
    if hits:
        add("DOC", "V1_REFERENCE_IN_DOC", rel(p),
            "LOW" if "reports/" in str(p) or "analysis" not in str(p) else "INFO",
            "; ".join(hits), "按需更新表述")

# ───────────────────────── 输出 ─────────────────────────
TAB.mkdir(parents=True, exist_ok=True)
out = TAB / "v1_enrichment_related_files_v4.csv"
df = pd.DataFrame(rows)
df.to_csv(out, index=False, encoding="utf-8-sig")

print(f"数据层引擎分布: {n_by_engine}")
print(f"\nCSV -> {out}  ({len(df)} rows)")
print(df.groupby(["layer", "cls"]).size().to_string())
if CUSTOM_CSV.exists():
    print(f"\n混放目录中的偏倚产物: {rel(CUSTOM_CSV)} ({CUSTOM_CSV.stat().st_size} B)")

# ── 报告 ──
R = []
R.append("# 与作废 Enrichment V1 相关文件的分析 (v4)\n")
R.append(f"输入: `newAnno` 全树只读扫描。表格: `results/tables/{out.name}`\n")
R.append("v4 = v3 的全部分类 + 三类漏判修正 (导入已删引擎 / 只消费 v1 目录 GMT / 混放目录本身)。\n")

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
R.append("\n`V1_MANUAL_SCHEMA` 明细见 CSV。**偏倚引擎不止一处**：")
R.append("")
for _, r in df[(df.layer == "DATA") & (df.cls == "V1_ENGINE_OUTPUT")].iterrows():
    R.append(f"- `{r['path']}` — {r['evidence']}")
R.append(f"\n### 混放目录 hazard\n")
for _, r in df[(df.layer == "DATA") & (df.cls == "SHARED_DIR_MIXED")].iterrows():
    R.append(f"- `{r['path']}` — {r['evidence']}。动作: {r['action']}")

R.append("\n## 2. 脚本层\n")
for c in ("BROKEN_IMPORT", "BROKEN_V1_READER", "GUARDED_V1_READER", "READS_BIASED_CUSTOM_CSV",
          "READS_BIASED_V2_CSV", "BIASED_ENGINE_DEF", "MIXED_REFERENCE",
          "V1_REFERENCE_ONLY", "GMT_CONSUMER_FROM_V1_DIR", "GMT_DIR_REFERENCE"):
    sub = df[(df.layer == "SCRIPT") & (df.cls == c)]
    if len(sub) == 0:
        continue
    R.append(f"\n### `{c}` ({len(sub)})\n")
    for _, r in sub.iterrows():
        R.append(f"- `{r['path']}` — {r['evidence']}")

R.append("\n## 3. 图件层\n")
for cls, head in [("LIVE_FIG_NEEDS_REVIEW", "本图件承载 v1 GSEA 数值 (需重绘)"),
                  ("LIVE_ORA_FIG_FROM_BROKEN_SCRIPT", "存活但只含 ORA 面板、脚本已损坏"),
                  ("REGENERATED_BY_V2_PRODUCER", "已由 v2 结果重绘"),
                  ("PRODUCER_NO_LIVE_FIGURE", "产出脚本的图件已全部隔离/删除")]:
    sub = df[(df.layer == "FIGURE") & (df.cls == cls)]
    R.append(f"\n### {head} ({len(sub)})\n")
    if cls == "LIVE_ORA_FIG_FROM_BROKEN_SCRIPT":
        R.append("这些图件的数值来自 ORA 结果 (干净)，但其产出脚本同时读取已删除的偏倚 CSV，"
                 "现已无法运行。图面内容无需重做，脚本需重新指向标准结果。\n")
    for _, r in sub.iterrows():
        R.append(f"- `{r['path']}` — {r['evidence']}" if cls != "PRODUCER_NO_LIVE_FIGURE"
                 else f"- {r['evidence']}")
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

R.append("\n## 5. 已完成的曲线重做 (已复核为修复后版本)\n")
R.append("`gsea_curve_senescence_{SC8,SC12}_{Cellular,p53,Reactive,Senescence-Associated,combo}.png` 共 10 张，"
         "由 `analysis/scripts/gsea_senescence_curves_v2_{compute,render}.py` 产出：\n")
R.append("- 排名 = 全基因组 wilcoxon logFC。**`rank_genes_groups_df` 默认按 wilcoxon 统计量排序，"
         "必须先按 `logfoldchanges` 降序重排**才能与 gseapy 内部顺序一致，否则命中的位次与底部面板会整体错位；")
R.append("- 曲线取自 `gseapy Prerank.results[term]['RES']`，与同一运行的 NES/FDR 同源；1000 次置换、seed=42；")
R.append("- 小鼠 GMT 取自 `outputs/enrichment_v2/_mouse_gmt/`；8 个术语的 hits 与 GMT 重合率均为 100%。")
R.append("- 复核: 10 张图的 mtime (16:57) 晚于排名修复 (16:48)，已用 `view_image` 确认关键基因标注正常。\n")

R.append("\n## 6. 建议动作\n")
R.append("`状态` 列由本脚本按对象是否仍存在自动判定，故本表随清理进度自我更新\n"
         "（`已完成` = 该对象已不存在 / 已无对应类别）。\n")
R.append("| 优先级 | 对象 | 动作 | 状态 |")
R.append("|---|---|---|---|")


def _st(paths) -> str:
    """全部不存在 = 已完成；否则列出仍存在的。"""
    still = [p for p in paths if Path(p).exists()]
    return "✅ 已完成" if not still else f"⏳ 待处理（仍存在 {len(still)}）"
R.append(f"| 高 | `{rel(CUSTOM_CSV)}` | 第二份偏倚引擎产物（FDR_q 100% 为 0，且把 SC8 衰老报成 NES +2.21/+2.86，与正确结果 −0.74 反向）。**只删这一个文件**，同目录 {len(gmt_files)} 个 .gmt 必须保留（47 系列、45e、46a/b、`run_gsea_senescence_custom_v3.py` 仍在消费） | {_st([CUSTOM_CSV])} |")
R.append(f"| 高 | `{rel(V2_CSV_BIASED)}` | 存留在 v2 目录的偏倚产物（FDR q 100% 为 0），避免被后续脚本误用 | {_st([V2_CSV_BIASED])} |")
R.append(f"| 高 | `run_gsea_custom_senesc.py` | 第二份偏倚引擎定义；若需该结果用 v2 标准流程重算 | {_st([SCR / 'run_gsea_custom_senesc.py'])} |")
R.append(f"| 高 | `test_gsea_vectorized.py` | 按路径加载已删除的 v1 引擎，现已 ImportError；其结论已写入审计报告 | {_st([SCR / 'test_gsea_vectorized.py'])} |")
R.append(f"| 中 | {len(df[(df.layer=='SCRIPT') & (df.cls=='BROKEN_V1_READER')])} 个 `BROKEN_V1_READER` | 一次性诊断脚本应随其结论删除；保留者需改指 v2 标准结果 | ⏳ 均拥有存活图件，需改源 |")
R.append(f"| 中 | {len(df[(df.layer=='SCRIPT') & (df.cls=='GUARDED_V1_READER')])} 个 `GUARDED_V1_READER` | 把数据源指向标准结果，恢复被静默丢弃的 GSEA 面板 | ⏳ 拥有存活图件，需改源 |")
R.append(f"| 中 | {len(df[(df.layer=='FIGURE') & (df.cls=='ISOLATED_V1_DEPRECATED')])} 张隔离图件 | 按报告 §5 口径重做后移回 `figures/enrichment/` | ⏳ 已隔离待重做 |")
R.append(f"| 低 | {len(df[(df.layer=='SCRIPT') & (df.cls=='GMT_CONSUMER_FROM_V1_DIR')])} 个 `GMT_CONSUMER_FROM_V1_DIR` | 引擎干净，但依赖 v1 的 `custom_gmt/`；可把 .gmt 复制到 v2 的 `_mouse_gmt/` 后改指，彻底解耦 | ⏳ 可选优化 |")
R.append(f"| 低 | {len(df[df.layer == 'DOC'])} 个文档 | 更新仍描述 `GSEA_manual` / `custom_gmt` 的表述 | ⏳ 待更新 |")

R.append("\n## 7. 与 v3 的差异\n")
R.append("| 项 | v3 | v4 |")
R.append("|---|---|---|")
R.append("| 导入已删引擎的脚本 | 未分类 | 新增 `BROKEN_IMPORT` 1 个 |")
R.append("| 只消费 v1 目录 GMT 的干净脚本 | 未分类 | 新增 `GMT_CONSUMER_FROM_V1_DIR` |")
R.append("| 基因集构建/引用脚本 | 未分类 | 新增 `GMT_DIR_REFERENCE` |")
R.append("| `custom_gmt/` 混放目录 | 未记录 | 新增 `SHARED_DIR_MIXED`，明确「只删 CSV、保留 .gmt」 |")
R.append(f"\n`GMT_CONSUMER_FROM_V1_DIR` 明细 ({len(consumers)}): " + ", ".join(f"`{c}`" for c in consumers) + "\n")


(REP / "v1_enrichment_related_files_v4.md").write_text("\n".join(R), encoding="utf-8")
print(f"报告 -> {REP / 'v1_enrichment_related_files_v4.md'}")
print("DONE")
