#!/usr/bin/env python
"""run_all.py — 一键执行 V3(newAnno) 全流程管线

从 V2(wisp_analysis/run_all.py)移植并适配 V3 目录结构。与 V2 的差异:
  * 阶段编号不同(V2 共 8 阶段, stage05=恶性亚群/stage08=GRN; V3 的
    stage05=inferCNV 验证, stage08=GRN), 因此步骤表按 V3 实际脚本重写。
  * 支持 R 步骤(Rscript)与 PowerShell 编排步骤(kind=ps), V2 只有 Python。
  * 显式声明「外部依赖」与「不可在本机重跑」的步骤(见 EXTERNAL 注释),
    而不是像 V2 那样静默跳过。

判定规则(与 V2 一致, 幂等可重跑):
  * 一个步骤的 outputs 全部存在  -> done, 跳过
  * required_inputs 有缺失      -> blocked, 跳过并说明原因
  * 其余                        -> pending, 顺序执行

用法:
    S:\\python\\python.exe newAnno\\run_all.py --list
    S:\\python\\python.exe newAnno\\run_all.py
    S:\\python\\python.exe newAnno\\run_all.py --only s08_grn
    S:\\python\\python.exe newAnno\\run_all.py --from s06_subset --force
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent          # newAnno/
PROJ = ROOT.parent                              # 项目根

PYTHON = r"S:\python\python.exe"
RSCRIPT = r"S:\R-4.5.2\bin\Rscript.exe"
POWERSHELL = "powershell"

D = "newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad"   # 主对象(151,363 cells)
MALIG = "newAnno/stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad"

# 每步: id, stage, kind, script, inputs(必须存在, 否则 blocked), outputs(全存在=done), note
STAGES: list[dict] = [
    dict(id="s00_dbs", stage="00", kind="py",
         script="stage08_grn/scripts/00_download_cistarget_dbs.py",
         inputs=[], outputs=[], manual=True,
         note="一次性下载 cisTarget 参考库(~1.6GB 网络); 仅在重建环境时手动运行"),

    dict(id="s01_qc", stage="01", kind="py",
         script="stage01_qc_integration/scripts/01_qc_figures_v3.py",
         inputs=[D],
         outputs=["newAnno/stage01_qc_integration/outputs/tables/qc_summary.csv",
                  "newAnno/stage01_qc_integration/outputs/tables/group_cell_counts.csv"]),

    dict(id="s02_markers", stage="02", kind="py",
         script="stage02_cell_annotation/scripts/stage02_compute_markers_v3.py",
         inputs=[D],
         outputs=["newAnno/stage02_cell_annotation/outputs/markers/all_cluster_markers.csv",
                  "newAnno/stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv"]),

    dict(id="s02_figures", stage="02", kind="py",
         script="stage02_cell_annotation/scripts/figure_stage02_markers_v3.py",
         inputs=["newAnno/stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv"],
         outputs=["newAnno/stage02_cell_annotation/outputs/figures/01c_cluster_marker_heatmap.png"]),

    dict(id="s02_dotplot", stage="02", kind="py",
         script="stage02_cell_annotation/scripts/figure_marker_dotplot_type_cluster_v3.py",
         inputs=["newAnno/stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv"],
         outputs=["newAnno/stage02_cell_annotation/outputs/figures/"
                  "01b_marker_dotplot_type_cluster_v3.png"]),

    dict(id="s03_enrichr", stage="03", kind="py",
         script="stage03_enrichment/scripts/stage03_enrichr_only.py",
         inputs=["newAnno/stage02_cell_annotation/outputs/markers/all_cluster_markers.csv"],
         outputs=["newAnno/stage03_enrichment/outputs/tables/cluster_0"]),

    dict(id="s03_gsea", stage="03", kind="py",
         script="stage03_enrichment/scripts/stage03_gsea_only_v2.py",
         inputs=[D, "newAnno/stage06_malignant_subcluster/outputs/enrichment_v2/_mouse_gmt"],
         outputs=["newAnno/stage03_enrichment/outputs/gsea_v2"],
         note="读取 stage06 生成的 mouse GMT -> 与 s06_enrichment 互为前后依赖(见 README)"),

    dict(id="s05_infercnv", stage="05", kind="py",
         script="stage05_infercnv_validation/scripts/01_infercnv_rerun_v3.py",
         inputs=[D],
         outputs=["newAnno/stage05_infercnv_validation/outputs/infercnv_validation.h5ad"]),

    dict(id="s06_subset", stage="06", kind="py",
         script="stage06_malignant_subcluster/scripts/01_rebuild_subset_v3.py",
         inputs=[D],
         outputs=[MALIG],
         note="把恶性子集写回 stage01 输出目录(跨阶段写, 与 V2 结构不同)"),

    dict(id="s06_trajectories", stage="06", kind="py",
         script="stage06_malignant_subcluster/scripts/02_merge_trajectories_v3.py",
         inputs=["newAnno/stage06_malignant_subcluster/outputs/malig_v3_meta.csv",
                 "newAnno/stage06_malignant_subcluster/outputs/malig_v3_diffmap.csv"],
         outputs=["newAnno/stage06_malignant_subcluster/outputs/tables"],
         note="依赖 R(destiny/slingshot)产生的 diffmap/伪时序中间文件"),

    dict(id="s06_figures", stage="06", kind="py",
         script="stage06_malignant_subcluster/scripts/03_figure_generation_v3.py",
         inputs=[MALIG],
         outputs=["newAnno/stage06_malignant_subcluster/outputs/figures"]),

    dict(id="s06_enrichment", stage="06", kind="py",
         script="stage06_malignant_subcluster/scripts/04_enrichment_analysis_v3.py",
         inputs=[MALIG],
         outputs=["newAnno/stage06_malignant_subcluster/outputs/enrichment"],
         note="另读取外部路径 R:\\scRNA_mice\\outputs\\NoGLIR\\enrichment(跨项目输入)"),

    dict(id="s04_export_ctcl", stage="04", kind="py",
         script="analysis/scripts/export_cellchat_v3_ctcl.py",
         inputs=[D],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cell_metadata_v3_ctcl.csv"]),

    dict(id="s04_export_sc", stage="04", kind="py",
         script="analysis/scripts/export_cellchat_v3_sc.py",
         inputs=[D, MALIG],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cell_metadata_v3_sc.csv"]),

    dict(id="s04_cellchat_ctcl", stage="04", kind="R",
         script="stage04_cell_communication/scripts/run_cellchat_v3_ctcl.R",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cell_metadata_v3_ctcl.csv"],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_result_v3_ctcl.rds",
                  "newAnno/stage04_cell_communication/outputs/cellchat/"
                  "cellchat_v3_ctcl_interactions_all.csv"]),

    dict(id="s04_cellchat_sc", stage="04", kind="R",
         script="stage04_cell_communication/scripts/run_cellchat_v3_sc.R",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cell_metadata_v3_sc.csv"],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_result_v3_sc.rds",
                  "newAnno/stage04_cell_communication/outputs/cellchat/"
                  "cellchat_v3_sc_interactions_all.csv"]),

    dict(id="s04_extract", stage="04", kind="R",
         script="stage04_cell_communication/scripts/extract_cellchat_v3_ctcl.R",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_ctcl.rds"],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_ctcl_extract"]),

    dict(id="s04_extract_sc", stage="04", kind="R",
         script="stage04_cell_communication/scripts/extract_cellchat_v3_sc.R",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_sc.rds"],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_sc_extract"]),

    dict(id="s04_extract_ntrk", stage="04", kind="R",
         script="stage04_cell_communication/scripts/extract_cellchat_v3_ntrk.R",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_ctcl.rds"],
         outputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_ntrk_extract"]),

    dict(id="s04_png", stage="04", kind="py",
         script="stage04_cell_communication/scripts/export_cellchat_figures_png.py",
         inputs=["newAnno/stage04_cell_communication/outputs/cellchat/cellchat_v3_sc.rds"],
         outputs=["newAnno/stage04_cell_communication/outputs/figures/cellchat"]),

    dict(id="s08_input", stage="08", kind="py",
         script="stage08_grn/scripts/01_build_grn_input.py",
         inputs=[D],
         outputs=["newAnno/stage08_grn/outputs/grn_input/expr_subsample.parquet",
                  "newAnno/stage08_grn/outputs/grn_input/gene_panel.txt",
                  "newAnno/stage08_grn/outputs/grn_input/tf_list.txt"]),

    dict(id="s08_grn", stage="08", kind="py",
         script="stage08_grn/scripts/02_grn_grnboost2.py",
         inputs=["newAnno/stage08_grn/outputs/grn_input/expr_subsample.parquet"],
         outputs=["newAnno/stage08_grn/outputs/grn/adjacencies.tsv",
                  "newAnno/stage08_grn/outputs/grn/grn_run_meta.json"]),

    dict(id="s08_regulons", stage="08", kind="ps",
         script="stage08_grn/scripts/03_run_cistarget_shards.ps1",
         inputs=["newAnno/stage08_grn/outputs/grn/adjacencies.tsv"],
         outputs=["newAnno/stage08_grn/outputs/regulons/regulons.tsv",
                  "newAnno/stage08_grn/outputs/regulons/regulon_run_meta.json"],
         note="生产配置 = 12 个 shard 并行(每 shard 单核, 显式注册 SerialParam) + 自动 merge。"
              "直接单进程跑 03_regulons_rcistarget.R 只会写 regulons_raw_shard01of01.tsv "
              "且不会合并出 regulons.tsv。merge 只打印 shard 文件数、不做完整性断言: "
              "跑完必须确认 regulons_raw_shard*of12.tsv 共 12 个"),

    dict(id="s08_aucell", stage="08", kind="R",
         script="stage08_grn/scripts/04_aucell_regulon_activity.R",
         inputs=["newAnno/stage08_grn/outputs/regulons/regulons.tsv", D],
         outputs=["newAnno/stage08_grn/outputs/aucell/aucell_regulon_activity.parquet"]),

    dict(id="s08_downstream", stage="08", kind="py",
         script="stage08_grn/scripts/05_regulon_downstream.py",
         inputs=["newAnno/stage08_grn/outputs/aucell/aucell_regulon_activity.parquet"],
         outputs=["newAnno/stage08_grn/outputs/tables"]),

    dict(id="s08_depth", stage="08", kind="py",
         script="stage08_grn/scripts/05b_regulon_depth_sensitivity.py",
         inputs=["newAnno/stage08_grn/outputs/tables/regulon_dynamics_malignant.csv"],
         outputs=["newAnno/stage08_grn/outputs/tables/regulon_depth_matched_summary.csv"]),

    dict(id="s08_figure", stage="08", kind="py",
         script="stage08_grn/scripts/06_fig_scenic_regulons.py",
         inputs=["newAnno/stage08_grn/outputs/tables/regulon_depth_matched_summary.csv"],
         outputs=["newAnno/stage08_grn/outputs/figures/fig_GRN1_scenic_regulons.png"]),

    dict(id="s07_velocity", stage="07", kind="external", script="",
         inputs=[], outputs=[],
         note="BAM->loom 生产管线, 运行在远程主机/VM(非本机), 产物经网盘落到 "
              "stage07_rna_velocity/; 本机不可重跑, 不可作为 run_all 的步骤执行"),
]


def status(step: dict) -> str:
    """done | blocked | pending | manual | external"""
    if step["kind"] == "external":
        return "external"
    if step.get("manual"):
        return "manual"
    outs = [ROOT.parent / o for o in step["outputs"]]
    if outs and all((p.is_file() or (p.is_dir() and any(p.iterdir()))) for p in outs):
        return "done"
    missing = [i for i in step["inputs"] if not (ROOT.parent / i).exists()]
    if missing:
        return "blocked"
    return "pending"


def run_step(step: dict, interp: dict) -> bool:
    script = ROOT / step["script"]
    if step["kind"] == "ps":
        cmd = [interp["ps"], "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(script)]
    else:
        cmd = [interp[step["kind"]], str(script)]
    print(f"   $ {' '.join(cmd)}", flush=True)
    t0 = __import__("time").time()
    rc = subprocess.run(cmd, cwd=str(PROJ)).returncode
    print(f"   exit={rc}  ({__import__('time').time() - t0:.1f}s)", flush=True)
    return rc == 0


def main() -> int:
    ap = argparse.ArgumentParser(description="V3(newAnno) 管线一键执行")
    ap.add_argument("--list", action="store_true", help="只列出步骤与状态")
    ap.add_argument("--only", metavar="ID", help="只运行指定步骤")
    ap.add_argument("--from", dest="from_id", metavar="ID", help="从指定步骤开始")
    ap.add_argument("--force", action="store_true", help="忽略 outputs 存在检查, 强制重跑")
    ap.add_argument("--dry-run", action="store_true", help="只打印将要执行的命令")
    ap.add_argument("--python", default=PYTHON)
    ap.add_argument("--rscript", default=RSCRIPT)
    args = ap.parse_args()
    interp = {"py": args.python, "R": args.rscript, "ps": POWERSHELL}

    print("=" * 78)
    print("newAnno (V3) pipeline runner")
    print(f"  python : {args.python}")
    print(f"  Rscript: {args.rscript}")
    print("=" * 78)

    st = {s["id"]: status(s) for s in STAGES}
    for s in STAGES:
        tag = {"done": "done   ", "blocked": "BLOCKED", "pending": "pending",
               "manual": "manual ", "external": "EXTERNAL"}[st[s["id"]]]
        line = f"  [{tag}] {s['id']:<18} {s['kind']:<4} {s['script'] or '-'}"
        print(line)
        if s.get("note"):
            print(f"             note: {s['note']}")
    n_done = sum(1 for v in st.values() if v == "done")
    print(f"\n  {n_done} done / {len(STAGES)} steps declared\n")
    if args.list:
        return 0

    todo = [s for s in STAGES if st[s["id"]] == "pending"]
    if args.only:
        todo = [s for s in STAGES if s["id"] == args.only]
        if not todo:
            print(f"no such step: {args.only}")
            return 2
    elif args.from_id:
        ids = [s["id"] for s in STAGES]
        if args.from_id not in ids:
            print(f"no such step: {args.from_id}")
            return 2
        todo = [s for s in STAGES[ids.index(args.from_id):] if st[s["id"]] in ("pending", "done")]
    if args.force:
        todo = [s for s in todo if s["kind"] != "external"]
    blocked = {s["id"]: [i for i in s["inputs"] if not (ROOT.parent / i).exists()]
               for s in STAGES if st[s["id"]] == "blocked"}
    for k, v in blocked.items():
        print(f"  ! blocked {k}: missing input(s) {v}")

    if not todo:
        print("nothing to do.")
        return 0
    if args.dry_run:
        for s in todo:
            print(f"  would run: {interp[s['kind']]} {ROOT / s['script']}")
        return 0

    for s in todo:
        print(f"\n>>> [{s['id']}] {s['script']}")
        if not run_step(s, interp):
            print(f"!!! step {s['id']} failed — stopping pipeline")
            return 1
    print("\nall requested steps finished.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
