#!/usr/bin/env python3
import sys, re

def read_sdf_atoms(sdf_path):
    """读取 SDF 第一个分子的原子元素符号列表（按 V2000 原子块顺序）"""
    with open(sdf_path) as f:
        lines = f.readlines()

    # 找到第一个 counts line：形如 " 42 46  0  0  0  0  0  0  0  0999 V2000"
    counts_idx = None
    for i, ln in enumerate(lines):
        if ln.rstrip().endswith("V2000"):
            counts_idx = i
            break
    if counts_idx is None:
        sys.exit("未找到 V2000 counts line，请确认 SDF 格式")

    natoms = int(lines[counts_idx][:3].strip())
    atoms = []
    for k in range(natoms):
        atom_line = lines[counts_idx + 1 + k]
        # V2000 原子行：x y z element_symbol ...
        parts = atom_line.split()
        # element 通常在第 4 列（index 3），但要防御性地找第一个纯字母 token
        elem = None
        for tok in parts[3:]:
            if re.fullmatch(r"[A-Za-z][A-Za-z]?", tok) and tok not in ("", "0"):
                elem = tok
                break
        atoms.append(elem)
    return atoms

def main(sdf_path, tsv_path):
    elements = read_sdf_atoms(sdf_path)
    print(f"配体原子数: {len(elements)}")
    from collections import Counter
    print("元素组成:", dict(Counter(elements)))
    print()

    # 读取 RF 结果
    rows = []
    with open(tsv_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for ln in f:
            if not ln.strip():
                continue
            cols = ln.rstrip("\n").split("\t")
            rec = dict(zip(header, cols))
            rec["LAtom"] = int(rec["LAtom"])
            rec["PAtom"] = int(rec["PAtom"])
            rec["Distance"] = float(rec["Distance"])
            rec["RF"] = float(rec["RF"])
            rec["RawRF"] = float(rec["RawRF"])
            rec["elem"] = elements[rec["LAtom"]] if rec["LAtom"] < len(elements) else "?"
            rows.append(rec)

    # 按配体原子汇总
    by_ligand = {}
    for r in rows:
        by_ligand.setdefault(r["LAtom"], []).append(r)

    print("=" * 70)
    print("每个配体原子的相互作用汇总（按最高 RF 排序）")
    print("=" * 70)
    print(f"{'LAtom':>6} {'Elem':>5} {'#Int':>5} {'maxRF':>8} {'maxRawRF':>9}  细节(PAtom@dist→RF)")
    summary = []
    for latom, rs in by_ligand.items():
        max_rf = max(x["RF"] for x in rs)
        max_raw = max(x["RawRF"] for x in rs)
        detail = ", ".join(f"P{x['PAtom']}@{x['Distance']:.2f}→{x['RF']:.2f}" for x in rs)
        summary.append((max_rf, latom, rs[0]["elem"], len(rs), max_raw, detail))
    for max_rf, latom, elem, n, max_raw, detail in sorted(summary, reverse=True):
        print(f"{latom:>6} {elem:>5} {n:>5} {max_rf:>8.3f} {max_raw:>9.3f}  {detail}")

    # 专门回答氟的问题
    print()
    print("=" * 70)
    print("氟原子 (F) 的 RF > 1 相互作用")
    print("=" * 70)
    f_hits = [r for r in rows if r["elem"] == "F" and r["RF"] > 1.0]
    if not f_hits:
        # 也检查一下有没有 F 但 RF 都不大于 1
        f_rows = [r for r in rows if r["elem"] == "F"]
        if not f_rows:
            print("配体中没有任何氟原子参与 RF 相互作用。")
        else:
            print(f"氟原子参与了 {len(f_rows)} 条相互作用，但 RF 均 ≤ 1.0：")
            for r in sorted(f_rows, key=lambda x: -x["RF"]):
                print(f"  LAtom={r['LAtom']}  PAtom={r['PAtom']}  "
                      f"dist={r['Distance']:.3f}  RF={r['RF']:.4f}  ({r['P2LGeom']}/{r['L2PGeom']})")
    else:
        print(f"✓ 发现 {len(f_hits)} 条氟原子参与的 RF > 1 相互作用：")
        for r in sorted(f_hits, key=lambda x: -x["RF"]):
            print(f"  LAtom={r['LAtom']}  PAtom={r['PAtom']}  "
                  f"dist={r['Distance']:.3f}  RF={r['RF']:.4f}  "
                  f"({r['P2LGeom']} / {r['L2PGeom']})")

    # 顺便报告所有 RF > 1 的相互作用（不限元素）
    print()
    print("=" * 70)
    print("所有 RF > 1 的相互作用（按 RF 降序）")
    print("=" * 70)
    for r in sorted([x for x in rows if x["RF"] > 1.0], key=lambda x: -x["RF"]):
        print(f"  LAtom={r['LAtom']}({r['elem']:>2})  PAtom={r['PAtom']:>4}  "
              f"dist={r['Distance']:.3f}  RF={r['RF']:.4f}  "
              f"P2L={r['P2LGeom']:<10} L2P={r['L2PGeom']}")

if __name__ == "__main__":
    sdf = sys.argv[1] if len(sys.argv) > 1 else "9zjd_ligand.sdf"
    tsv = sys.argv[2] if len(sys.argv) > 2 else "rf_result.tsv"
    main(sdf, tsv)
