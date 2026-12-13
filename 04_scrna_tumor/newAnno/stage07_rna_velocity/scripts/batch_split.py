"""批量分卷 14 例 BAM（排除 GLIR-1/2，跳过已完成的样本）。

输出：<root>/parts/<样本目录>/possorted_genome_bam_partNN.bam
每卷 15GB（SVIP 单文件上限 20GB，留余量）。
"""
import os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from split_bam import split_file

ROOT = r"D:\ALL Data\SMZY\20250609小鼠scRNA\16例小鼠All_BAM"
PARTS_ROOT = os.path.join(ROOT, "parts")
PART_GB = 15.0

SKIP = {"34794", "34724"}   # GLIR-1/GLIR-2 排除
DONE = {"1_1_34798"}        # GL-3 已单独分卷

def main():
    os.makedirs(PARTS_ROOT, exist_ok=True)
    t0 = time.time()
    samples = [d for d in sorted(os.listdir(ROOT))
               if os.path.isdir(os.path.join(ROOT, d)) and d not in SKIP | DONE]
    print(f"待分卷 {len(samples)} 例: {samples}")
    for i, s in enumerate(samples, 1):
        bam = os.path.join(ROOT, s, "outs", "possorted_genome_bam.bam")
        if not os.path.exists(bam):
            print(f"[SKIP] {s}: BAM 不存在 {bam}")
            continue
        out = os.path.join(PARTS_ROOT, s)
        t1 = time.time()
        print(f"\n===== [{i}/{len(samples)}] {s} =====")
        split_file(bam, PART_GB, out)
        print(f"[{s}] 耗时 {(time.time()-t1)/60:.1f} min")
    print(f"\n全部完成，总耗时 {(time.time()-t0)/60:.1f} min")

if __name__ == "__main__":
    main()
