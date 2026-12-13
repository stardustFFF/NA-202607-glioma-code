#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RNA velocity 流水线 worker — 百度网盘中转自动流水（断点续跑）。

对每个样本(BAM目录)：轮询 /parts/<BAMDIR>/ 分卷到齐(字节数与 MANIFEST 完全一致)
 -> 6 并发 bypy 下载 -> cat 合并 -> samtools quickcheck 校验
 -> 构造 cellranger outs 布局(symlink BAM + gzip barcodes)
 -> velocyto run10x -> loom 拷贝至 looms/ -> 清理分卷与 BAM。
检查点 pipeline/state.json；日志 logs/pipeline.log；stdout 实时进度。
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
GTF = os.path.join(BASE, "ref", "gencode.vM25.annotation.gtf.gz")
BYPY = os.path.join(HOME, "miniconda3", "envs", "velocyto", "bin", "bypy")
VELOCYTO = os.path.join(HOME, "miniconda3", "envs", "velocyto", "bin", "velocyto")
SAMTOOLS = os.path.join(HOME, "miniconda3", "envs", "velocyto", "bin", "samtools")
PY38 = os.path.join(HOME, "miniconda3", "envs", "velocyto", "bin", "python")
REMOTE = "/parts"
MAX_DL_CONC = 6
POLL_SEC = 300
DL_TIMEOUT = 9000
RUN10X_TIMEOUT = 5 * 3600
RETRY_DL = 3
RETRY_RUN = 2
FREE_NEED_GB = 45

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
    return {s: {"status": "pending"} for s in MAP}

def save_state(st):
    os.makedirs(PIPE, exist_ok=True)
    tmp = STATE + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, STATE)

def bypy_list_dir(remdir):
    """返回 {name: size}，目录不存在返回 {}。"""
    out = subprocess.run([BYPY, "list", remdir], capture_output=True, text=True, timeout=120)
    res = {}
    for line in (out.stdout or "").splitlines():
        line = line.strip()
        if line.startswith("F "):
            parts = line.split()
            if len(parts) >= 3 and parts[1].endswith(".bam"):
                try:
                    res[parts[1]] = int(parts[2])
                except ValueError:
                    pass
    return res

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
            log(f"dl timeout {a+1}/{RETRY_DL}: {os.path.basename(local)}")
        time.sleep(30)
    return False

def fetch_parts(bamdir, manifest_parts, parts_dir):
    """并发下载样本全部分卷；返回 True 表示全部就位。"""
    jobs = [(f"/parts/{bamdir}/{name}", os.path.join(parts_dir, name)) for name in manifest_parts]
    ok = {os.path.basename(loc): os.path.getsize(loc) for _, loc in jobs if os.path.exists(loc)}
    todo = [(r, l) for r, l in jobs if ok.get(os.path.basename(l)) != manifest_parts[os.path.basename(l)]]
    if not todo:
        return True
    log(f"download {len(todo)} parts of {bamdir} (concurrency={MAX_DL_CONC})")
    done = True
    with ThreadPoolExecutor(max_workers=MAX_DL_CONC) as ex:
        futs = {ex.submit(dl_one, r, l): l for r, l in todo}
        for fut in as_completed(futs):
            if not fut.result():
                done = False
    if not done:
        return False
    for name, size in manifest_parts.items():
        p = os.path.join(parts_dir, name)
        if not os.path.exists(p) or os.path.getsize(p) != size:
            log(f"size mismatch {name}")
            return False
    return True

def sample_ready(bamdir, manifest_parts):
    rem = bypy_list_dir(f"{REMOTE}/{bamdir}")
    return all(rem.get(n) == s for n, s in manifest_parts.items())

def process_sample(bamdir, st):
    mp = MANIFEST[bamdir]
    parts_dir = os.path.join(BAMS_ROOT, bamdir, "parts")
    merged = os.path.join(BAMS_ROOT, bamdir, "possorted_genome_bam.bam")
    outs = os.path.join(CR_ROOT, bamdir, "outs")
    loom_tmp = os.path.join(CR_ROOT, bamdir, "velocyto", f"{bamdir}.loom")
    loom_dst = os.path.join(LOOMS, f"{bamdir}.loom")

    if not sample_ready(bamdir, mp):
        return st  # 还没到齐

    # 空间检查
    free_gb = shutil.disk_usage(HOME).free / 1e9
    if free_gb < FREE_NEED_GB:
        log(f"disk low ({free_gb:.0f}GB), wait")
        return st

    st[bamdir] = {"status": "downloading", "ts": time.time()}
    save_state(st)
    if not fetch_parts(bamdir, mp, parts_dir):
        st[bamdir] = {"status": "pending", "msg": "download failed", "ts": time.time()}
        save_state(st)
        return st

    # 合并
    st[bamdir] = {"status": "merging", "ts": time.time()}
    save_state(st)
    if not (os.path.exists(merged) and os.path.getsize(merged) == mp["total"]):
        log(f"merge {bamdir}")
        with open(merged, "wb") as out:
            for name in mp["parts"]:
                with open(os.path.join(parts_dir, name), "rb") as fh:
                    shutil.copyfileobj(fh, out, 64 * 1024 * 1024)
    if os.path.getsize(merged) != mp["total"]:
        st[bamdir] = {"status": "pending", "msg": "merge size mismatch", "ts": time.time()}
        save_state(st)
        return st
    qc = subprocess.run([SAMTOOLS, "quickcheck", "-v", merged], capture_output=True, text=True, timeout=600)
    if qc.returncode != 0:
        st[bamdir] = {"status": "pending", "msg": f"quickcheck fail: {qc.stderr[:200]}", "ts": time.time()}
        save_state(st)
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

    # velocyto run10x（已存在 loom 则跳过）
    st[bamdir] = {"status": "running", "ts": time.time()}
    save_state(st)
    run_ok = False
    for a in range(RETRY_RUN):
        if os.path.exists(loom_dst) and os.path.getsize(loom_dst) > 10_000_000:
            run_ok = True
            break
        # 防止上次残留 loom 触发 run10x 的 assert
        shutil.rmtree(os.path.join(CR_ROOT, bamdir, "velocyto"), ignore_errors=True)
        log(f"velocyto run10x {bamdir} attempt {a+1}")
        cmd = [VELOCYTO, "run10x", "-@", "8", "--samtools-memory", "2000",
               os.path.join(CR_ROOT, bamdir), GTF]
        try:
            with open(os.path.join(BASE, "logs", f"{bamdir}.run10x.log"), "a") as lf:
                r = subprocess.run(cmd, stdout=lf, stderr=lf, timeout=RUN10X_TIMEOUT)
            if r.returncode == 0 and os.path.exists(loom_tmp) and os.path.getsize(loom_tmp) > 10_000_000:
                os.makedirs(LOOMS, exist_ok=True)
                shutil.copy2(loom_tmp, loom_dst)
                run_ok = True
                break
            log(f"run10x {bamdir} rc={r.returncode}")
        except subprocess.TimeoutExpired:
            log(f"run10x {bamdir} timeout")
    if not run_ok:
        st[bamdir] = {"status": "pending", "msg": "run10x failed", "ts": time.time()}
        save_state(st)
        return st

    # QA: loom 维度（细胞数 vs barcode 数）
    qa = ""
    try:
        q = subprocess.run([PY38, "-c",
            "import loompy,sys; d=loompy.connect(sys.argv[1]); print(d.shape[1]); d.close()",
            loom_dst], capture_output=True, text=True, timeout=300)
        ncells = int(q.stdout.strip().splitlines()[0])
        qa = f"loom cells={ncells} barcodes={nbc} ratio={ncells/nbc:.2f}"
    except Exception as e:
        qa = f"qa skipped: {e}"
    log(f"done {bamdir}: {qa}")

    # 清理（分卷 + 合并 BAM + cellranger 布局）
    st[bamdir] = {"status": "done", "msg": qa, "ts": time.time()}
    save_state(st)
    shutil.rmtree(parts_dir, ignore_errors=True)
    if os.path.lexists(merged):
        os.remove(merged)
    shutil.rmtree(os.path.join(CR_ROOT, bamdir), ignore_errors=True)
    log(f"cleaned {bamdir}")
    return st

def main():
    log(f"worker start; samples={list(MAP)}")
    while True:
        st = load_state()
        progressed = False
        for bamdir in MAP:
            if st.get(bamdir, {}).get("status") == "done":
                continue
            nst = process_sample(bamdir, st)
            if nst is not st:
                st = nst
            if st.get(bamdir, {}).get("status") == "done":
                progressed = True
        pending = [s for s, v in st.items() if v.get("status") != "done"]
        log(f"poll: done={len(MAP)-len(pending)}/{len(MAP)} remaining={pending}")
        if not pending:
            log("ALL DONE")
            return 0
        time.sleep(POLL_SEC)

if __name__ == "__main__":
    sys.exit(main())
