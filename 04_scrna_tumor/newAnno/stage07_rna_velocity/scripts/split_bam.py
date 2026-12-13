"""把 BAM 拆成指定大小分卷（纯字节切分，不修改内容，cat 合并即还原）。

用途：百度网盘单文件上限（免费 4GB / SVIP 20GB），21.8GB 的 BAM 必须分卷上传。
用法：
    python split_bam.py <bam_path> <part_size_GB> [out_dir]
例：
    python split_bam.py "D:\\ALL Data\\SMZY\\20250609小鼠scRNA\\16例小鼠All_BAM\\1_1_34798\\outs\\possorted_genome_bam.bam" 4
输出：<out_dir>/<样本>_part01.bam, <样本>_part02.bam, ...
合并：cat <样本>_part* > possorted_genome_bam.bam   (Linux)
"""
import os, sys, math

def split_file(path, part_gb, out_dir=None):
    total = os.path.getsize(path)
    part_size = int(part_gb * 1024**3)
    n_parts = math.ceil(total / part_size)
    stem = os.path.splitext(os.path.basename(path))[0]
    if out_dir is None:
        out_dir = os.path.dirname(path)
    os.makedirs(out_dir, exist_ok=True)
    width = len(str(n_parts))
    with open(path, 'rb') as src:
        for i in range(1, n_parts + 1):
            out = os.path.join(out_dir, f"{stem}_part{i:0{width}d}.bam")
            done = 0
            with open(out, 'wb') as dst:
                while done < part_size:
                    chunk = src.read(min(64 * 1024 * 1024, part_size - done))
                    if not chunk:
                        break
                    dst.write(chunk)
                    done += len(chunk)
            print(f"[{i}/{n_parts}] {out}  {done/1e9:.2f} GB")
    print(f"\n完成：{n_parts} 个分卷，总 {total/1e9:.2f} GB")
    parts = " ".join(f"{stem}_part{k:0{width}d}.bam" for k in range(1, n_parts + 1))
    print(f"合并命令(Linux):  cat {parts} > possorted_genome_bam.bam")

if __name__ == "__main__":
    bam = sys.argv[1]
    gb = float(sys.argv[2]) if len(sys.argv) > 2 else 4.0
    out = sys.argv[3] if len(sys.argv) > 3 else None
    split_file(bam, gb, out)
