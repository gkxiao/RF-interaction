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

def classify(
