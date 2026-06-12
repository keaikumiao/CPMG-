#!/usr/bin/env python3
"""将 ASCII 输出文件重命名为中文名称，同时修复温度符号编码"""
import os, shutil, sys

SRC = "/tmp/ethanol_output_ascii"
DST = sys.argv[1] if len(sys.argv) > 1 else "/Users/keaikumiao/Desktop/乙醇水/质子拆分/原始数据/单指数拟合数据"

NAME_MAP = {
    "Water": "纯水",
    "EtOH": "纯乙醇",
    "D2O": "纯重水",
    "E1W9": "乙醇1水9",
    "E1D9": "乙醇1重水9",
    "E2W8": "乙醇2水8",
    "E2D8": "乙醇2重水8",
    "E3W7": "乙醇3水7",
    "E3D7": "乙醇3重水7",
    "E4W6": "乙醇4水6",
    "E4D6": "乙醇4重水6",
    "E5W5": "乙醇5水5",
    "E5D5": "乙醇5重水5",
    "E6W4": "乙醇6水4",
    "E6D4": "乙醇6重水4",
    "E7W3": "乙醇7水3",
    "E7D3": "乙醇7重水3",
    "E8W2": "乙醇8水2",
    "E8D2": "乙醇8重水2",
    "E9W1": "乙醇9水1",
    "E9D1": "乙醇9重水1",
}

def fix_degree(name):
    """修复 °C 符号的双重 UTF-8 编码乱码"""
    # The double-encoded "°" (C2 B0) appearing as "Â°" (C3 82 C2 B0)
    # Fix by decoding the garbled bytes back
    try:
        # Encode as latin-1 to get the raw bytes, then decode as utf-8
        fixed = name.encode('latin-1').decode('utf-8')
        return fixed
    except (UnicodeDecodeError, UnicodeEncodeError):
        return name

def rename_file(old_name, ascii_code, cn_name):
    """替换文件名中的 ASCII 代码为中文名"""
    if old_name.startswith(ascii_code):
        return old_name.replace(ascii_code, cn_name, 1)
    return old_name

def main():
    if not os.path.isdir(SRC):
        print(f"Source not found: {SRC}")
        sys.exit(1)

    # Remove old symlink and create real directory
    if os.path.islink(DST):
        os.unlink(DST)
    os.makedirs(DST, exist_ok=True)

    print(f"Renaming files from {SRC} to {DST}")
    print("=" * 60)

    total_files = 0
    for ascii_code, cn_name in NAME_MAP.items():
        src_dir = os.path.join(SRC, ascii_code)
        if not os.path.isdir(src_dir):
            print(f"  SKIP: {ascii_code} (not found)")
            continue

        dst_dir = os.path.join(DST, cn_name)
        os.makedirs(dst_dir, exist_ok=True)

        for fname in sorted(os.listdir(src_dir)):
            old_path = os.path.join(src_dir, fname)
            # Step 1: Fix double-encoded degree symbol
            new_fname = fix_degree(fname)
            # Step 2: Replace ASCII code with Chinese name
            new_fname = rename_file(new_fname, ascii_code, cn_name)
            new_path = os.path.join(dst_dir, new_fname)

            if os.path.exists(new_path):
                os.remove(new_path)
            shutil.copy2(old_path, new_path)
            total_files += 1

        print(f"  {ascii_code} -> {cn_name} ({len(os.listdir(dst_dir))} files)")

    # Copy and rename global summary
    global_src = os.path.join(SRC, "global_summary.xlsx")
    if os.path.exists(global_src):
        global_dst = os.path.join(DST, "全部样品_单指数拟合汇总.xlsx")
        shutil.copy2(global_src, global_dst)
        total_files += 1
        print(f"\n  global_summary.xlsx -> 全部样品_单指数拟合汇总.xlsx")

    dirs = [d for d in os.listdir(DST) if os.path.isdir(os.path.join(DST, d))]
    print(f"\n{'='*60}")
    print(f"Done! {len(dirs)} sample folders, {total_files} files total.")
    print(f"Output: {DST}")

    # Show a sample
    if dirs:
        sample_dir = os.path.join(DST, sorted(dirs)[0])
        print(f"\nSample: {os.path.basename(sample_dir)}/")
        for f in sorted(os.listdir(sample_dir))[:4]:
            print(f"  {f}")

if __name__ == "__main__":
    main()
