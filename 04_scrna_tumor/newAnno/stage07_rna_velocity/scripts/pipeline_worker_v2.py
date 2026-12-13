#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RNA velocity 流水线 worker v2 — 百度网盘中转自动流水。

v2 相对 v1 修复:
  1) 限流: 每轮仅 list /parts 顶层一次; 只对顶层出现的样本目录逐个子目录 list,
     两次 list 之间 sleep 2s。
  2) PATH 注入: run10x 内部 subprocess 调用 samtools, 需要 velocyto env 的 bin 在 PATH。
  3) 幂等 done: looms/<样本>.loom 存在且 >10MB 即视为完成(即使 state.json 丢失)。
  4) run10x 前清理残留 cellsorted 半成品。

流程(每样本): 轮询到齐(字节与 MANIFEST 完全一致) -> 6 并发 bypy 下载
 -> cat 合并 -> samtools quickcheck -> cellranger outs 布局(symlink BAM + gzip barcodes)
 -> velocyto run10x -> loom QA -> 拷贝 looms/ -> 清理中间产物。
检查点 pipeline/state.json; 日志 logs/pipeline.log。
"""
import json, os, shutil, subprocess, sys, time, gzip
from concurrent.futures import ThreadPoolExecutor, as_completed

HOME = os.path.expanduser("~")
BASE = os.path.join(HOME, "rna_velocity")
BAMS_ROOT = os.path.join(BASE, "bams")
CR_ROOT = os.path.join(BASE, "cellranger")
LOOMS = os.path.join(BASE, "looms")
BC_ROOT = os.path.join(BASE, "barcodes")
PIPE = os.path.join(BASE, "pipeline")
STATE = os.path.join(PIPE, "state.json")
LOG = os.path.join(BASE, "logs", "pipeline.log")
GTF = os.path.join(BASE, "ref", "gencode.vM25.annotation.gtf")
ENV_BIN = os.path.join(HOME, "miniconda3", "envs", "velocyto", "bin")
BYPY = os.path.join(ENV_BIN, "bypy")
VELOCYTO = os.path.join(ENV_BIN, "velocyto")
SAMTOOLS = os.path.join(ENV_BIN, "samtools")
REMOTE = "/parts"
MAX_DL_CONC = 6
POLL_SEC = 240
LIST_SLEEP = 2.0
DL_TIMEOUT = 7200
RUN10X_TIMEOUT = 7 * 3600
RETRY_DL = 3
RETRY_RUN = 2
FREE_NEED_GB = 60
LOOM_MIN_BYTES = 10_000_000

MANIFEST = {"1_1_34798": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5691309043}, "total": 21797436403}, "1_2_31936": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5659579769}, "total": 21765707129}, "1_3_34722": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5705980404}, "total": 21812107764}, "1_4_34720": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5770790674}, "total": 21876918034}, "2_1_03239": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 8564428524}, "total": 24670555884}, "2_2_34717": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5867306954}, "total": 21973434314}, "2_3_03231": {"parts": {"possorted_genome_bam_part1.bam": 11437786482}, "total": 11437786482}, "3233": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5108621249}, "total": 21214748609}, "3236": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5066213816}, "total": 21172341176}, "34718": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4655593220}, "total": 20761720580}, "3_1_03242": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5789795718}, "total": 21895923078}, "3_2_03246": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 3048736102}, "total": 19154863462}, "3_4_03240": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4488986251}, "total": 20595113611}, "3_5_03243": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4527358756}, "total": 20633486116}}
MAP = {"1_1_34798": "GL_3", "1_2_31936": "GL_2", "1_3_34722": "GL_4", "1_4_34720": "GL_1", "2_1_03239": "AZ_2", "2_2_34717": "AZ_1", "2_3_03231": "AZ_3", "3233": "AZIRre_1", "3236": "AZIRre_2", "34718": "AZIRre_3", "3_1_03242": "AZIR_2", "3_2_03246": "AZIR_1", "3_4_03240": "AZIR_3", "3_5_03243": "AZIR_4"}

def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")

def load_state():
    if os.path.exists(STATE):
        try:
            return json.load(open(STATE))
        except Exception:
            pass
    st = {}
    for s in MAP:
        loom = os.path.join(LOOMS, f"{s}.loom")
        st[s] = {"status": "done", "msg": "loom exists"} if (os.path.exists(loom) and os.path.getsize(loom) > LOOM_MIN_BYTES) else {"status": "pending"}
    return st

def save_state(st):
    os.makedirs(PIPE, exist_ok=True)
    tmp = STATE + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, STATE)

def _parse_list(out):
    """解析 bypy list 输出 -> {name: size} (仅 F 行 .bam)。"""
    res = {}
    for line in (out or "").splitlines():
        line = line.strip()
        if line.startswith("F "):
            parts = line.split()
            if len(parts) >= 3 and parts[1].endswith(".bam"):
                try:
                    res[parts[1]] = int(parts[2])
                except ValueError:
                    pass
    return res

def bypy_list(remdir):
    """单次 list; 返回 {name: size} 或 None(失败)。"""
    try:
        out = subprocess.run([BYPY, "list", remdir], capture_output=True, text=True, timeout=120)
        if out.returncode != 0:
            return None
        return _parse_list(out.stdout)
    except Exception:
        return None

def list_top_level():
    """顶层 list -> 出现的样本目录名集合(容忍失败)。"""
    out = subprocess.run([BYPY, "list", REMOTE], capture_output=True, text=True, timeout=120)
    dirs = set()
    for line in (out.stdout or "").splitlines():
        parts = line.strip().split()
        if len(parts) >= 1 and parts[0] == "D":
            dirs.add(parts[1])
    return dirs

def sample_remote_ready(bamdir, manifest_parts):
    """样本在网盘的分卷是否全部到齐(字节一致)。只应在顶层 list 确认目录存在后调用。"""
    rem = bypy_list(f"{REMOTE}/{bamdir}")
    if rem is None:
        return False
    return all(rem.get(n) == s for n, s in manifest_parts.items())

def dl_one(remote, local):
    os.makedirs(os.path.dirname(local), exist_ok=True)
    if os.path.exists(local) and os.path.getsize(local) > 0:
        return True
    for a in range(RETRY_DL):
        try:
            r = subprocess.run([BYPY, "download", remote, local],
                               capture_output=True, text=True, timeout=DL_TIMEOUT)
            if r.returncode == 0 and os.path.exists(local) and os.path.getsize(local) > 0:
                return True
            log(f"dl retry {a+1}/{RETRY_DL}: {os.path.basename(local)} rc={r.returncode}")
        except subprocess.TimeoutExpired:
            log(f"dl timeout {a+1}/{RETRY_DL}: {os.path.basename(local)} (bypy 将续传)")
        time.sleep(30)
    return False

def fetch_parts(bamdir, manifest_parts, parts_dir):
    jobs = [(f"{REMOTE}/{bamdir}/{name}", os.path.join(parts_dir, name)) for name in manifest_parts]
    todo = []
    for r, l in jobs:
        if not (os.path.exists(l) and os.path.getsize(l) == manifest_parts[os.path.basename(l)]):
            todo.append((r, l))
    if not todo:
        return True
    log(f"download {len(todo)} parts of {bamdir} (concurrency={MAX_DL_CONC})")
    with ThreadPoolExecutor(max_workers=MAX_DL_CONC) as ex:
        futs = {ex.submit(dl_one, r, l): l for r, l in todo}
        for fut in as_completed(futs):
            if not fut.result():
                log(f"download failed for a part of {bamdir}")
                return False
    for name, size in manifest_parts.items():
        p = os.path.join(parts_dir, name)
        if not os.path.exists(p) or os.path.getsize(p) != size:
            log(f"size mismatch {name} after download")
            return False
    return True

def process_sample(bamdir, st):
    mp = MANIFEST[bamdir]
    parts_dir = os.path.join(BAMS_ROOT, bamdir, "parts")
    merged = os.path.join(BAMS_ROOT, bamdir, "possorted_genome_bam.bam")
    outs = os.path.join(CR_ROOT, bamdir, "outs")
    loom_dst = os.path.join(LOOMS, f"{bamdir}.loom")
    logf = os.path.join(BASE, "logs", f"{bamdir}.run10x.log")

    # 幂等: loom 已落盘
    if os.path.exists(loom_dst) and os.path.getsize(loom_dst) > LOOM_MIN_BYTES:
        st[bamdir] = {"status": "done", "msg": "loom exists", "ts": time.time()}
        save_state(st)
        return st

    if not sample_remote_ready(bamdir, mp):
        return st

    free_gb = shutil.disk_usage(HOME).free / 1e9
    if free_gb < FREE_NEED_GB:
        log(f"disk low ({free_gb:.0f}GB < {FREE_NEED_GB}), wait")
        return st

    st[bamdir] = {"status": "downloading", "ts": time.time()}; save_state(st)
    if not fetch_parts(bamdir, mp, parts_dir):
        st[bamdir] = {"status": "pending", "msg": "download failed", "ts": time.time()}; save_state(st)
        return st

    st[bamdir] = {"status": "merging", "ts": time.time()}; save_state(st)
    if not (os.path.exists(merged) and os.path.getsize(merged) == mp["total"]):
        log(f"merge {bamdir}")
        os.makedirs(os.path.dirname(merged), exist_ok=True)
        with open(merged, "wb") as out:
            for name in mp["parts"]:
                with open(os.path.join(parts_dir, name), "rb") as fh:
                    shutil.copyfileobj(fh, out, 64 * 1024 * 1024)
    if os.path.getsize(merged) != mp["total"]:
        st[bamdir] = {"status": "pending", "msg": "merge size mismatch", "ts": time.time()}; save_state(st)
        return st
    qc = subprocess.run([SAMTOOLS, "quickcheck", "-v", merged], capture_output=True, text=True, timeout=900)
    if qc.returncode != 0:
        st[bamdir] = {"status": "pending", "msg": f"quickcheck fail: {qc.stderr[:200]}", "ts": time.time()}; save_state(st)
        return st
    log(f"merged+checked {bamdir} ({mp['total']/1e9:.1f}GB)")

    # cellranger outs 布局
    os.makedirs(os.path.join(outs, "filtered_feature_bc_matrix"), exist_ok=True)
    if not os.path.lexists(os.path.join(outs, "possorted_genome_bam.bam")):
        os.symlink(merged, os.path.join(outs, "possorted_genome_bam.bam"))
    bc_src = os.path.join(BC_ROOT, f"{MAP[bamdir]}_barcodes.tsv")
    bc_dst = os.path.join(outs, "filtered_feature_bc_matrix", "barcodes.tsv.gz")
    if not os.path.exists(bc_dst):
        with open(bc_src, "rb") as fh, gzip.open(bc_dst, "wb") as gz:
            shutil.copyfileobj(fh, gz)
    nbc = sum(1 for _ in open(bc_src))
    log(f"barcodes {nbc} for {bamdir}")

    # velocyto run10x
    st[bamdir] = {"status": "running", "ts": time.time()}; save_state(st)
    run_ok = False
    for a in range(RETRY_RUN):
        # 清理上次可能残留的 cellsorted 半成品(不碰 symlink)
        cs = os.path.join(outs, "cellsorted_possorted_genome_bam.bam")
        if os.path.exists(cs):
            os.remove(cs)
        if os.path.exists(loom_dst):
            break
        log(f"velocyto run10x {bamdir} attempt {a+1}")
        cmd = [VELOCYTO, "run10x", "-@", "8", "--samtools-memory", "2000", os.path.join(CR_ROOT, bamdir), GTF]
        try:
            with open(logf, "a") as lf:
                r = subprocess.run(cmd, stdout=lf, stderr=lf, timeout=RUN10X_TIMEOUT)
            if r.returncode == 0 and os.path.exists(loom_dst) and os.path.getsize(loom_dst) > LOOM_MIN_BYTES:
                run_ok = True
                break
            log(f"run10x {bamdir} rc={r.returncode}")
        except subprocess.TimeoutExpired:
            log(f"run10x {bamdir} timeout")
    if not run_ok:
        st[bamdir] = {"status": "pending", "msg": "run10x failed", "ts": time.time()}; save_state(st)
        return st

    # QA: loom 细胞数 vs barcode 数
    qa = ""
    try:
        q = subprocess.run([os.path.join(ENV_BIN, "python"), "-c",
            "import loompy,sys; d=loompy.connect(sys.argv[1]); print(d.shape[1]); d.close()",
            loom_dst], capture_output=True, text=True, timeout=300)
        ncells = int(q.stdout.strip().splitlines()[0])
        qa = f"loom cells={ncells} barcodes={nbc} ratio={ncells/nbc:.2f}"
    except Exception as e:
        qa = f"qa skipped: {e}"
    log(f"done {bamdir}: {qa}")
    st[bamdir] = {"status": "done", "msg": qa, "ts": time.time()}; save_state(st)

    # 清理
    shutil.rmtree(parts_dir, ignore_errors=True)
    if os.path.lexists(merged):
        os.remove(merged)
    shutil.rmtree(os.path.join(CR_ROOT, bamdir), ignore_errors=True)
    log(f"cleaned {bamdir}; df: {shutil.disk_usage(HOME).free/1e9:.0f}GB free")
    return st

def main():
    os.environ["PATH"] = ENV_BIN + os.pathsep + os.environ.get("PATH", "")
    log(f"worker v2 start; samples={len(MAP)}")
    while True:
        st = load_state()
        done_n = sum(1 for v in st.values() if v.get("status") == "done")
        try:
            top = list_top_level()
        except Exception as e:
            log(f"top list failed: {e}; retry next round")
            time.sleep(POLL_SEC)
            continue
        progressed = False
        for bamdir in MAP:
            if st.get(bamdir, {}).get("status") == "done":
                continue
            if bamdir not in top:
                continue
            time.sleep(LIST_SLEEP)  # 限流保护
            nst = process_sample(bamdir, st)
            if nst is not st:
                st = nst
            if st.get(bamdir, {}).get("status") == "done":
                progressed = True
        pending = [s for s, v in st.items() if v.get("status") != "done"]
        log(f"poll: done={done_n}/{len(MAP)} in_progress={[s for s,v in st.items() if v.get('status') not in ('done','pending')]} pending_remote={[s for s in pending if s in top]} waiting_upload={[s for s in pending if s not in top]}")
        if not pending:
            log("ALL DONE")
            return 0
        time.sleep(POLL_SEC)

if __name__ == "__main__":
    sys.exit(main())
