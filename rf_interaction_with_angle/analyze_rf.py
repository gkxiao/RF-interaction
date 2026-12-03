#!/usr/bin/env python3
"""
analyze_rf.py – 基于 RF interaction analysis 的 TSV 报告生成器
用法: python analyze_rf.py [-i input.tsv] [-o output.txt]
"""

import argparse
import sys
from collections import defaultdict

def parse_tsv(filepath):
    """解析 TSV，返回列表字典"""
    rows = []
    with open(filepath, 'r') as f:
        header = f.readline().strip().split('\t')
        for line in f:
            vals = line.strip().split('\t')
            if len(vals) != len(header):
                continue
            row = dict(zip(header, vals))
            # 转换数值类型
            try:
                row['idx'] = int(row['idx'])
                row['PAtom'] = int(row['PAtom'])
                row['LAtom'] = int(row['LAtom'])
                row['PType'] = int(row['PType'])
                row['LType'] = int(row['LType'])
                row['Distance'] = float(row['Distance'])
                row['RelDistance'] = float(row['RelDistance'])
                row['P2LAngle'] = float(row['P2LAngle'])
                row['L2PAngle'] = float(row['L2PAngle'])
                row['P2LTorsion'] = float(row['P2LTorsion'])
                row['L2PTorsion'] = float(row['L2PTorsion'])
                row['RawRF'] = float(row['RawRF'])
                row['RF'] = float(row['RF'])
            except (ValueError, KeyError) as e:
                print(f"Warning: Skipping malformed line: {line.strip()} ({e})", file=sys.stderr)
                continue
            rows.append(row)
    return rows

def classify(row):
    """
    根据蛋白原子名称和配体原子类型判断相互作用类别。
    返回一个类别字符串。
    """
    res = row['Residue']
    atom_name = row['PAtomName'].upper()
    ltype = row['LType']

    # 经典氢键：蛋白侧为 N 或 O 供体/受体，距离 < 3.5，RF > 1.5（宽松）
    if atom_name in ('ND2', 'NE2', 'NH1', 'NH2', 'NZ', 'OG', 'OG1', 'OH', 'OD1', 'OD2', 'OE1', 'OE2'):
        if row['Distance'] <= 3.5 and row['RF'] >= 1.5:
            return 'Classical H-bond'
        elif row['Distance'] <= 3.5 and row['RF'] >= 1.0:
            return 'Weak H-bond'

    # 芳香堆积：蛋白原子为芳香环碳（CE1, CE2, CZ, CD1, CD2, CG 等），配体为芳香碳（LType 29,88,18 等）
    if atom_name in ('CE1', 'CE2', 'CZ', 'CD1', 'CD2', 'CG', 'CG1', 'CG2') and ltype in (7, 29, 88, 182, 185):
        if row['RF'] >= 1.5:
            return 'Aromatic stacking'
        else:
            return 'Aromatic contact'

    # 氟相关：配体原子类型为 101 (C-F aromatic), 104 (C-F aliphatic) 等
    if ltype in (101, 104, 244):
        return 'Fluorine-related'

    # 其余按 RF 值粗略分类
    if row['RF'] >= 1.5:
        return 'Strong contact'
    elif row['RF'] >= 1.0:
        return 'Moderate contact'
    else:
        return 'Non-competitive'

def generate_report(rows, output_file=None):
    """生成结构化报告并打印/写入文件"""
    out = sys.stdout if output_file is None else open(output_file, 'w')

    # 分类并排序
    classified = [(row, classify(row)) for row in rows]
    classified.sort(key=lambda x: x[0]['RF'], reverse=True)

    # 表头
    out.write("=" * 150 + "\n")
    out.write("RF Interaction Analysis Report\n")
    out.write(f"Total entries: {len(rows)}\n")
    out.write(f"Generated from TSV data\n")
    out.write("=" * 150 + "\n\n")

    # 表格
    header_fmt = "{:<6} {:<8} {:<12} {:<10} {:<6} {:<8} {:<10} {:<10} {:<12} {:<12} {:<20}"
    out.write(header_fmt.format(
        "Idx", "Residue", "PAtomName", "LAtom", "Dist", "RelDist", "RF_total",
        "P2LAngle", "L2PAngle", "Category", "Note"
    ))
    out.write("\n" + "-" * 148 + "\n")

    for row, cat in classified:
        note = ""
        if cat == 'Fluorine-related':
            # 检查蛋白原子是否为极性供体
            if row['PAtomName'].upper() in ('ND2','NE2','OG','OG1','OH','NH1','NH2'):
                note = "Potential H-bond? Check manually"
            else:
                note = "Hydrophobic/polar contact, no H-bond"
        elif cat.startswith('Classical H-bond'):
            note = "Strong polar anchor"
        elif cat.startswith('Aromatic stacking'):
            note = "Pi-stacking candidate"
        elif row['RelDistance'] < -0.1:
            note = "Shorter than optimal"

        out.write("{:<6} {:<8} {:<12} {:<10} {:<6.3f} {:<+8.3f} {:<10.3f} {:<10.1f} {:<12.1f} {:<20} {}\n".format(
            row['idx'],
            row['Residue'],
            row['PAtomName'],
            row['LAtom'],
            row['Distance'],
            row['RelDistance'],
            row['RF'],
            row['P2LAngle'],
            row['L2PAngle'],
            cat,
            note
        ))

    out.write("-" * 148 + "\n\n")

    # === 分类汇总 ===
    summary = defaultdict(list)
    for row, cat in classified:
        summary[cat].append(row)

    out.write("=" * 80 + "\n")
    out.write("CLASSIFICATION SUMMARY\n")
    out.write("=" * 80 + "\n")
    for cat in sorted(summary.keys(), key=lambda c: -len(summary[c])):
        entries = summary[cat]
        avg_rf = sum(r['RF'] for r in entries) / len(entries)
        out.write(f"\n{cat} ({len(entries)} entries, avg RF = {avg_rf:.2f})\n")
        for r in entries[:5]:  # 最多显示5条
            out.write(f"   {r['Residue']} {r['PAtomName']} -- LAtom{r['LAtom']}: "
                      f"dist={r['Distance']:.3f}Å, RF={r['RF']:.3f}\n")
        if len(entries) > 5:
            out.write(f"   ... and {len(entries)-5} more\n")

    # === 关键发现 ===
    out.write("\n" + "=" * 80 + "\n")
    out.write("KEY FINDINGS\n")
    out.write("=" * 80 + "\n")

    # 1. 最强接触
    top3 = classified[:3]
    out.write("\n1. Top 3 competitive interactions (by RF_total):\n")
    for row, cat in top3:
        out.write(f"   - {row['Residue']} {row['PAtomName']} ↔ LAtom{row['LAtom']}: "
                  f"RF={row['RF']:.2f}, dist={row['Distance']:.3f}Å, "
                  f"RelDist={row['RelDist']:+.3f} ({cat})\n")

    # 2. 氟分析
    fluorine_rows = [r for r, c in classified if c == 'Fluorine-related']
    if fluorine_rows:
        out.write("\n2. Fluorine interactions ({} contacts):\n".format(len(fluorine_rows)))
        for r in fluorine_rows:
            out.write(f"   LAtom{r['LAtom']} -- {r['Residue']} {r['PAtomName']}: "
                      f"dist={r['Distance']:.3f}Å, RF={r['RF']:.3f}, "
                      f"RelDist={r['RelDist']:+.3f}\n")
        # 检查是否有极性供体参与
        polar_fluorine = [r for r in fluorine_rows if r['PAtomName'].upper() in ('ND2','NE2','OG','OG1','OH')]
        if polar_fluorine:
            out.write("   ⚠ Some fluorine contacts involve polar protein atoms; manual inspection recommended.\n")
        else:
            out.write("   ✅ No fluorine contact involves a classical H-bond donor (N-H/O-H). "
                      "Fluorine role is hydrophobic/shape complementarity.\n")

    # 3. 芳香堆积
    aromatic_rows = [r for r, c in classified if c.startswith('Aromatic')]
    if aromatic_rows:
        out.write(f"\n3. Aromatic stacking/contacts ({len(aromatic_rows)} contacts):\n")
        for r in aromatic_rows[:5]:
            out.write(f"   {r['Residue']} {r['PAtomName']} ↔ LAtom{r['LAtom']}: "
                      f"RF={r['RF']:.2f}, dist={r['Distance']:.3f}Å\n")

    # 4. 需要注意的条目
    caution = [r for r, c in classified if r['RelDistance'] < -0.15 and r['Distance'] < 3.0]
    if caution:
        out.write(f"\n4. ⚠ Contacts shorter than optimal (RelDist < -0.15, dist < 3.0Å):\n")
        for r in caution:
            out.write(f"   {r['Residue']} {r['PAtomName']} ↔ LAtom{r['LAtom']}: "
                      f"dist={r['Distance']:.3f}Å, RelDist={r['RelDist']:+.3f}, RF={r['RF']:.3f}\n")

    out.write("\n" + "=" * 80 + "\n")
    out.write("Report generated by analyze_rf.py\n")
    out.write("=" * 80 + "\n")

    if output_file:
        out.close()
        print(f"Report saved to {output_file}")

def main():
    parser = argparse.ArgumentParser(description='Generate RF interaction analysis report from TSV')
    parser.add_argument('-i', '--input', default='rf_angles.tsv', help='Input TSV file (default: rf_angles.tsv)')
    parser.add_argument('-o', '--output', default=None, help='Output text file (optional, prints to stdout if omitted)')
    args = parser.parse_args()

    rows = parse_tsv(args.input)
    if not rows:
        print("No valid data found.", file=sys.stderr)
        sys.exit(1)
    generate_report(rows, args.output)

if __name__ == '__main__':
    main()
