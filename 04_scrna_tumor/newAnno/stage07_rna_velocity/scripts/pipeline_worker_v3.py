#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RNA velocity 批处理驱动器 v3 — 数据已全部在网盘，无轮询、无限流风险。

背景: v1/v2 每轮 list 触发百度 API 限流 -> 子目录 list 超时/空 -> 永不下载。
v3 放弃轮询: 启动后对每个样本恰 list 一次(宽松超时), 按【字节大小】匹配分卷
(免疫远端文件名差异), 然后 N_WORKERS 并发串行处理样本:
  下载(6并发) -> 合并 -> quickcheck -> 删分卷 -> cellranger outs 布局
  -> velocyto run10x -> loom QA -> 归档 looms/ -> 清理中间产物。
断点续跑: looms/<样本>.loom 存在即视为完成; state.json 记录进度。
"""
import json, os, shutil, subprocess, sys, time, gzip, threading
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
PY38 = os.path.join(ENV_BIN, "python")
REMOTE_ROOT = "/parts"
MAX_DL_CONC = 6
N_WORKERS = 2
LIST_TIMEOUT = 300
DL_TIMEOUT = 7200
RUN10X_TIMEOUT = 6 * 3600
RETRY_DL = 3
LOOM_MIN_BYTES = 10_000_000

MANIFEST = {"1_1_34798": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5691309043}, "total": 21797436403}, "1_2_31936": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5659579769}, "total": 21765707129}, "1_3_34722": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5705980404}, "total": 21812107764}, "1_4_34720": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5770790674}, "total": 21876918034}, "2_1_03239": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 8564428524}, "total": 24670555884}, "2_2_34717": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5867306954}, "total": 21973434314}, "2_3_03231": {"parts": {"possorted_genome_bam_part1.bam": 11437786482}, "total": 11437786482}, "3233": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5108621249}, "total": 21214748609}, "3236": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5066213816}, "total": 21172341176}, "34718": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4655593220}, "total": 20761720580}, "3_1_03242": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 5789795718}, "total": 21895923078}, "3_2_03246": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 3048736102}, "total": 19154863462}, "3_4_03240": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4488986251}, "total": 20595113611}, "3_5_03243": {"parts": {"possorted_genome_bam_part1.bam": 16106127360, "possorted_genome_bam_part2.bam": 4527358756}, "total": 20633486116}}
MAP = {"1_1_34798": "GL_3", "1_2_31936": "GL_2", "1_3_34722": "GL_4", "1_4_34720": "GL_1", "2_1_03239": "AZ_2", "2_2_34717": "AZ_1", "2_3_03231": "AZ_3", "3233": "AZIRre_1", "3236": "AZIRre_2", "34718": "AZIRre_3", "3_1_03242": "AZIR_2", "3_2_03246": "AZIR_1", "3_4_03240": "AZIR_3", "3_5_03243": "AZIR_4"}
LOCK = threading.Lock()

def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")

def load_state():
    if os.path.exists(STATE):
        try:
            st = json.load(open(STATE))
        except Exception:
            st = {}
    else:
        st = {}
    for s in MAP:
        loom = os.path.join(LOOMS, f"{s}.loom")
        if os.path.exists(loom) and os.path.getsize(loom) > LOOM_MIN_BYTES:
            st[s] = {"status": "done", "msg": "loom exists"}
        else:
            st[s] = {"status": "pending"}
    return st

def save_state(st):
    os.makedirs(PIPE, exist_ok=True)
    tmp = STATE + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, STATE)

def bypy_list(remdir):
    try:
        out = subprocess.run([BYPY, "list", remdir], capture_output=True, text=True, timeout=LIST_TIMEOUT)
        if out.returncode != 0:
            log(f"bypy list rc={out.returncode} for {remdir}: {out.stderr.strip()[:200]}")
            return None
    except subprocess.TimeoutExpired:
        log(f"bypy list TIMEOUT({LIST_TIMEOUT}s) for {remdir}")
        return None
    res = {}
    for line in (out.stdout or "").splitlines():
        parts = line.strip().split()
        if len(parts) >= 3 and parts[0] == "F":
            try:
                res[parts[1]] = int(parts[2])
            except ValueError:
                pass
    return res

def remote_map(bamdir):
    """远端分卷 -> {本地名: 远端名}; 按字节大小匹配(单目录内大小唯一)。
    返回 (mapping, reason) ; mapping=None 表示暂不可处理。"""
    rem = bypy_list(f"{REMOTE_ROOT}/{bamdir}")
    if rem is None:
        return None, "list_failed"
    mapping = {}
    missing = []
    for lname, lsize in MANIFEST[bamdir]["parts"].items():
        hits = [rn for rn, sz in rem.items() if sz == lsize]
        if not hits:
            missing.append(lname)
            continue
        mapping[lname] = lname if lname in rem else hits[0]
    if missing:
        return None, f"missing={missing} remote={sorted(rem.items())}"
    return mapping, "ok"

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
            log(f"dl retry {a+1}/{RETRY_DL}: {os.path.basename(local)} rc={r.returncode} {r.stderr.strip()[:150]}")
        except subprocess.TimeoutExpired:
            log(f"dl timeout {a+1}/{RETRY_DL}: {os.path.basename(local)} (bypy 将续传)")
        time.sleep(20)
    return False

def fetch_parts(bamdir, mapping, parts_dir):
    jobs = []
    for lname, rname in mapping.items():
        local = os.path.join(parts_dir, lname)
        want = MANIFEST[bamdir]["parts"][lname]
        if not (os.path.exists(local) and os.path.getsize(local) == want):
            jobs.append((f"{REMOTE_ROOT}/{bamdir}/{rname}", local))
    if not jobs:
        return True
    log(f"download {len(jobs)} part(s) of {bamdir} (concurrency={MAX_DL_CONC})")
    ok = True
    with ThreadPoolExecutor(max_workers=MAX_DL_CONC) as ex:
        futs = {ex.submit(dl_one, r, l): l for r, l in jobs}
        for fut in as_completed(futs):
            if not fut.result():
                ok = False
    if not ok:
        return False
    for lname, want in MANIFEST[bamdir]["parts"].items():
        p = os.path.join(parts_dir, lname)
        if not os.path.exists(p) or os.path.getsize(p) != want:
            log(f"size mismatch after download: {lname}")
            return False
    return True

def run_sample(bamdir, st):
    mp = MANIFEST[bamdir]
    parts_dir = os.path.join(BAMS_ROOT, bamdir, "parts")
    merged = os.path.join(BAMS_ROOT, bamdir, "possorted_genome_bam.bam")
    outs = os.path.join(CR_ROOT, bamdir, "outs")
    loom_dst = os.path.join(LOOMS, f"{bamdir}.loom")
    runlog = os.path.join(BASE, "logs", f"{bamdir}.run10x.log")

    # 1) 远端就绪核验(每样本每趟恰一次 list)
    mapping, reason = remote_map(bamdir)
    if mapping is None:
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": f"remote_not_ready: {reason}", "ts": time.time()}
            save_state(st)
        log(f"{bamdir}: SKIP ({reason})")
        return
    log(f"{bamdir}: remote OK {list(mapping.values())}")

    # 2) 下载
    with LOCK:
        st[bamdir] = {"status": "downloading", "ts": time.time()}
        save_state(st)
    if not fetch_parts(bamdir, mapping, parts_dir):
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": "download failed", "ts": time.time()}
            save_state(st)
        return

    # 3) 合并 + 校验
    with LOCK:
        st[bamdir] = {"status": "merging", "ts": time.time()}
        save_state(st)
    if not (os.path.exists(merged) and os.path.getsize(merged) == mp["total"]):
        log(f"merge {bamdir}")
        os.makedirs(os.path.dirname(merged), exist_ok=True)
        with open(merged, "wb") as out:
            for lname in mp["parts"]:
                with open(os.path.join(parts_dir, lname), "rb") as fh:
                    shutil.copyfileobj(fh, out, 64 * 1024 * 1024)
    if os.path.getsize(merged) != mp["total"]:
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": "merge size mismatch", "ts": time.time()}
            save_state(st)
        return
    qc = subprocess.run([SAMTOOLS, "quickcheck", "-v", merged], capture_output=True, text=True, timeout=900)
    if qc.returncode != 0:
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": f"quickcheck fail: {qc.stderr[:200]}", "ts": time.time()}
            save_state(st)
        return
    log(f"merged+checked {bamdir} ({mp['total']/1e9:.1f}GB); deleting parts")
    shutil.rmtree(parts_dir, ignore_errors=True)  # 省 ~21GB

    # 4) cellranger outs 布局
    os.makedirs(os.path.join(outs, "filtered_feature_bc_matrix"), exist_ok=True)
    if not os.path.lexists(os.path.join(outs, "possorted_genome_bam.bam")):
        os.symlink(merged, os.path.join(outs, "possorted_genome_bam.bam"))
    bc_src = os.path.join(BC_ROOT, f"{MAP[bamdir]}_barcodes.tsv")
    bc_dst = os.path.join(outs, "filtered_feature_bc_matrix", "barcodes.tsv.gz")
    if not os.path.exists(bc_dst):
        with open(bc_src, "rb") as fh, gzip.open(bc_dst, "wb") as gz:
            shutil.copyfileobj(fh, gz)
    nbc = sum(1 for _ in open(bc_src))
    if nbc == 0:
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": "barcodes empty!", "ts": time.time()}
            save_state(st)
        return
    log(f"{bamdir}: barcodes={nbc}")

    # 5) velocyto run10x
    with LOCK:
        st[bamdir] = {"status": "running", "ts": time.time()}
        save_state(st)
    velo_out = os.path.join(CR_ROOT, bamdir, "velocyto")
    loom_tmp = os.path.join(velo_out, f"{bamdir}.loom")
    shutil.rmtree(velo_out, ignore_errors=True)  # 防残留触发 Abort
    cs = os.path.join(outs, "cellsorted_possorted_genome_bam.bam")
    if os.path.exists(cs):
        os.remove(cs)
    cmd = [VELOCYTO, "run10x", "-@", "8", "--samtools-memory", "2000", os.path.join(CR_ROOT, bamdir), GTF]
    t0 = time.time()
    try:
        with open(runlog, "a") as lf:
            lf.write(f"\n===== run start {time.strftime('%F %T')} =====\n")
            r = subprocess.run(cmd, stdout=lf, stderr=lf, timeout=RUN10X_TIMEOUT)
    except subprocess.TimeoutExpired:
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": "run10x timeout", "ts": time.time()}
            save_state(st)
        log(f"{bamdir}: run10x TIMEOUT after {(time.time()-t0)/3600:.1f}h")
        return
    if r.returncode != 0 or not (os.path.exists(loom_tmp) and os.path.getsize(loom_tmp) > LOOM_MIN_BYTES):
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": f"run10x rc={r.returncode}", "ts": time.time()}
            save_state(st)
        log(f"{bamdir}: run10x FAILED rc={r.returncode} (see {runlog})")
        return
    log(f"{bamdir}: run10x OK in {(time.time()-t0)/3600:.2f}h")

    # 6) QA + 归档
    qa = ""
    try:
        q = subprocess.run([PY38, "-c",
            "import loompy,sys; d=loompy.connect(sys.argv[1]); print(d.shape[1]); d.close()",
            loom_tmp], capture_output=True, text=True, timeout=300)
        ncells = int(q.stdout.strip().splitlines()[0])
        qa = f"cells={ncells} barcodes={nbc} ratio={ncells/nbc:.2f}"
    except Exception as e:
        qa = f"qa skipped: {e}"
    os.makedirs(LOOMS, exist_ok=True)
    shutil.copy2(loom_tmp, loom_dst)
    if not (os.path.exists(loom_dst) and os.path.getsize(loom_dst) > LOOM_MIN_BYTES):
        with LOCK:
            st[bamdir] = {"status": "pending", "msg": "loom copy failed", "ts": time.time()}
            save_state(st)
        return
    with LOCK:
        st[bamdir] = {"status": "done", "msg": qa, "ts": time.time()}
        save_state(st)

    # 7) 清理
    if os.path.lexists(merged):
        os.remove(merged)
    shutil.rmtree(os.path.join(CR_ROOT, bamdir), ignore_errors=True)
    log(f"{bamdir}: DONE ({qa}); free={shutil.disk_usage(HOME).free/1e9:.0f}GB")

def worker_thread(tid, st, attempted):
    while True:
        with LOCK:
            pend = [s for s in MAP if st.get(s, {}).get("status") == "pending"]
        if not pend:
            return
        pick = [s for s in pend if s not in attempted]
        if not pick:
            log(f"thread{tid}: no new work; all remaining pending already attempted -> exit")
            return
        bamdir = pick[0]
        attempted.add(bamdir)
        log(f"thread{tid}: pick {bamdir} (pending={len(pend)})")
        run_sample(bamdir, st)

def main():
    os.environ["PATH"] = ENV_BIN + os.pathsep + os.environ.get("PATH", "")
    for d in (BAMS_ROOT, CR_ROOT, LOOMS, PIPE, os.path.join(BASE, "logs")):
        os.makedirs(d, exist_ok=True)
    log(f"=== driver v3 start; samples={len(MAP)}; workers={N_WORKERS} ===")
    time.sleep(60)  # 等 v2 取消后的限流退避
    st = load_state()
    done0 = sum(1 for v in st.values() if v.get("status") == "done")
    log(f"initial done={done0}/{len(MAP)}")
    attempted = set()
    threads = []
    for i in range(N_WORKERS):
        t = threading.Thread(target=worker_thread, args=(i + 1, st, attempted), daemon=True)
        t.start()
        threads.append(t)
    for t in threads:
        t.join()
    summary = {s: st.get(s, {}) for s in MAP}
    log("=== driver v3 finished ===")
    for s in sorted(MAP):
        v = summary[s]
        log(f"  {s}: {v.get('status')} {v.get('msg','')}")
    n_done = sum(1 for v in summary.values() if v.get("status") == "done")
    log(f"final done={n_done}/{len(MAP)}")
    return 0 if n_done == len(MAP) else 2

if __name__ == "__main__":
    sys.exit(main())
