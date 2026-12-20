#!/usr/bin/env python3
"""
analyze_rf.py – 基于 RF interaction analysis 的 TSV 报告生成器
用法: python analyze_rf.py -i input.tsv [-l ligand.sdf] [-o output.txt]
"""

import argparse
import re
import sys
import os
from collections import defaultdict


PROTEIN_RF_TYPES = {
    0: '?',
    1: 'C_ali_apol',
    2: 'C_ali_don',
    3: 'C_ali_weak_pol',
    4: 'C_pi_carbonyl',
    5: 'C_pi_don',
    6: 'C_pi_neg',
    7: 'C_pi_phenyl',
    8: 'C_pi_pos',
    9: 'Metal',
    10: 'N_amide_don',
    11: 'N_amide_don_tert',
    12: 'N_arom_don',
    13: 'N_arom_mix',
    14: 'N_don_pos',
    15: 'N_pi_don_pos',
    16: 'O_ali_mix',
    17: 'O_pi_acc',
    18: 'O_pi_acc_neg',
    19: 'O_pi_mix',
    20: 'S_apol',
    21: 'S_don',
    22: 'Se_don',
    23: 'Water',
}

LIGAND_RF_TYPES = {
    0: '?',
    1: 'Br_any',
    2: 'Br_aryl',
    3: 'C_acetylene_no_h',
    4: 'C_acetylene_polarized_ch',
    5: 'C_alkyl_polarized_aryl',
    6: 'C_alkyl_polarized_aryl_no_het',
    7: 'C_alkyl_tertiary_polarized_C,S,P_O,F',
    8: 'C_alkyl_tertiary_polarized_N,O,F',
    9: 'C_alkyl_tertiary_unpolarized',
    10: 'C_amide_prim_Csp2',
    11: 'C_amide_prim_Csp3',
    12: 'C_amide_sec_Csp2_Csp2',
    13: 'C_amide_sec_Csp2_Csp3',
    14: 'C_amide_sec_Csp3_Csp2',
    15: 'C_amide_sec_Csp3_Csp3',
    16: 'C_amide_tert_C_C',
    17: 'C_arom_amidine_three_neighbours',
    18: 'C_arom_c_no_h_c_n_no_don_acc',
    19: 'C_arom_c_no_h_n_acc_bridge',
    20: 'C_arom_c_no_h_n_acc_methyl_en',
    21: 'C_arom_c_no_h_n_acc_no_bridge',
    22: 'C_arom_c_no_h_n_don',
    23: 'C_arom_c_phen_ol_oxy',
    24: 'C_arom_ch',
    25: 'C_arom_ch_shielded_no_bridge_polarized_acc',
    26: 'C_arom_ch_shielded_polarized',
    27: 'C_arom_ch_shielded_unpolarized',
    28: 'C_arom_ch_shielded_unpolarized_no_chelating',
    29: 'C_arom_ch_shielded_weakly_polarized',
    30: 'C_arom_ch_unshielded_polarized',
    31: 'C_arom_ch_unshielded_unpolarized',
    32: 'C_arom_indole_2',
    33: 'C_arom_indole_3',
    34: 'C_arom_indole_4',
    35: 'C_arom_indole_5',
    36: 'C_arom_indole_6',
    37: 'C_arom_indole_7',
    38: 'C_arom_indole_a',
    39: 'C_arom_indole_b',
    40: 'C_arom_phenyl',
    41: 'C_arom_pyrazine',
    42: 'C_carbamate',
    43: 'C_carbonyl',
    44: 'C_carboxylate_Csp2',
    45: 'C_carboxylate_Csp3',
    46: 'C_cpro_ext',
    47: 'C_cpro_int',
    48: 'C_ester_acyclic_Csp2_Csp2',
    49: 'C_ester_acyclic_Csp2_Csp3',
    50: 'C_ester_acyclic_Csp3_Csp2',
    51: 'C_ester_acyclic_Csp3_Csp3',
    52: 'C_ethylene_ch',
    53: 'C_ethylene_ch2',
    54: 'C_ethylene_no_h',
    55: 'C_guan_amid_inium_polarized',
    56: 'C_guan_amid_inium_unpolarized',
    57: 'C_hydroxamate',
    58: 'C_imine_nh',
    59: 'C_imine_no_h',
    60: 'C_ketone_Csp2_Csp2',
    61: 'C_ketone_Csp3_Csp2',
    62: 'C_ketone_Csp3_Csp3',
    63: 'C_methoxy_arom',
    64: 'C_methyl_polarized_C,S,P_O,F',
    65: 'C_methyl_polarized_N,O,F',
    66: 'C_methyl_polarized_ammonium',
    67: 'C_methyl_polarized_aryl',
    68: 'C_methyl_unpolarized',
    69: 'C_methylen_polarized_aryl_no_het',
    70: 'C_methylene_alkyl_aryl',
    71: 'C_methylene_aryl_aryl',
    72: 'C_methylene_polarized_C,S,P_O,F',
    73: 'C_methylene_polarized_N,O,F',
    74: 'C_methylene_unpolarized',
    75: 'C_methylene_unpolarized_acyclic',
    76: 'C_methylene_unpolarized_cyclic',
    77: 'C_methylene_unpolarized_cyclic_no_heterocycle',
    78: 'C_methylene_unpolarized_cyclic_no_heterocycle_cycpro',
    79: 'C_nitrile',
    80: 'C_no_h_buried',
    81: 'C_pyridazine',
    82: 'C_pyridine_2',
    83: 'C_pyridine_3',
    84: 'C_pyridine_4',
    85: 'C_pyrimidine_2',
    86: 'C_pyrimidine_4',
    87: 'C_pyrimidine_5',
    88: 'C_sp2',
    89: 'C_sp2_het_no_h',
    90: 'C_sp2_no_het_no_h',
    91: 'C_sp3',
    92: 'C_tbut',
    93: 'C_thioamide',
    94: 'C_urea_prim',
    95: 'C_urea_sec_Csp2',
    96: 'C_urea_sec_Csp3',
    97: 'C_urea_tert',
    98: 'Cl_any',
    99: 'Cl_aryl',
    100: 'F_alkyl',
    101: 'F_aryl',
    102: 'F_cf',
    103: 'F_cf2',
    104: 'F_cf3',
    105: 'I_any',
    106: 'I_aryl',
    107: 'Metal',
    108: 'N_amide_acidic',
    109: 'N_amide_acyclic_sec',
    110: 'N_amide_acyclic_tert',
    111: 'N_amide_cyclic_tert',
    112: 'N_amide_prim_Csp2',
    113: 'N_amide_prim_Csp3',
    114: 'N_amide_sec',
    115: 'N_amide_sec_acyclic_Csp2_Csp2',
    116: 'N_amide_sec_acyclic_Csp2_Csp3',
    117: 'N_amide_sec_acyclic_Csp3_Csp2',
    118: 'N_amide_sec_acyclic_Csp3_Csp3',
    119: 'N_amide_sec_cyclic_Csp2_Csp2',
    120: 'N_amide_sec_cyclic_Csp2_Csp3',
    121: 'N_amide_sec_cyclic_Csp3_Csp2',
    122: 'N_amide_sec_cyclic_Csp3_Csp3',
    123: 'N_amide_tert_C_C',
    124: 'N_amine_acyclic_sec',
    125: 'N_amine_acyclic_tert',
    126: 'N_amine_cyclic_sec',
    127: 'N_amine_cyclic_tert',
    128: 'N_amine_prim',
    129: 'N_ammonium_ion',
    130: 'N_aniline_prim',
    131: 'N_aniline_sec_Csp2',
    132: 'N_aniline_sec_Csp3',
    133: 'N_aniline_tert_Csp2_Csp2',
    134: 'N_aniline_tert_Csp3_Csp3',
    135: 'N_arom_acceptor_n_don',
    136: 'N_arom_acceptor_shielded_CNH',
    137: 'N_arom_acceptor_shielded_no_CNH',
    138: 'N_arom_acceptor_unshielded',
    139: 'N_arom_donor_n_acc',
    140: 'N_arom_donor_shielded',
    141: 'N_arom_donor_unshielded',
    142: 'N_arom_no_don_acc',
    143: 'N_donor_pyridone',
    144: 'N_donor_uracil',
    145: 'N_guan_amid_inium_prim_polarized',
    146: 'N_guan_amid_inium_prim_unpolarized',
    147: 'N_guan_amid_inium_sec_polarized',
    148: 'N_guan_amid_inium_sec_unpolarized',
    149: 'N_hydroxamate',
    150: 'N_imidazole_acceptor_shielded',
    151: 'N_imidazole_acceptor_unshielded',
    152: 'N_imine_nh',
    153: 'N_imine_no_h',
    154: 'N_indole',
    155: 'N_nc2_sulfonamide',
    156: 'N_nh2_ext_hydrazine',
    157: 'N_nh2_sulfonamide',
    158: 'N_nh_hydrazine',
    159: 'N_nh_hydroxyl_amidine',
    160: 'N_nh_hydroxylamin',
    161: 'N_nh_int_hydrazine',
    162: 'N_nhc_sulfonamide',
    163: 'N_nitrile',
    164: 'N_nitro',
    165: 'N_no_h_hydrazine',
    166: 'N_no_h_hydroxyl_amdine_amid',
    167: 'N_no_h_hydroxylamin',
    168: 'N_pyrazine',
    169: 'N_pyridine',
    170: 'N_pyridine_ortho_amino',
    171: 'N_pyridine_para_amino',
    172: 'N_pyridinium',
    173: 'N_pyrimidine',
    174: 'N_pyrimidine_amino',
    175: 'N_tetrazole_ext',
    176: 'N_tetrazole_int',
    177: 'N_thioamide',
    178: 'N_triazole_acceptor',
    179: 'N_triazole_donor',
    180: 'N_urea_carbamate_prim',
    181: 'N_urea_carbamate_sec_Csp2',
    182: 'N_urea_carbamate_sec_Csp3',
    183: 'N_urea_carbamate_sec_Nsp2',
    184: 'N_urea_carbamate_sec_Nsp3',
    185: 'N_urea_carbamate_tert',
    186: 'N_urea_carbamate_tert_N',
    187: 'O_P_C_link',
    188: 'O_P_P_link',
    189: 'O_alcohol_Csp3',
    190: 'O_alcohol_Csp3_primary',
    191: 'O_alcohol_Csp3_secondary',
    192: 'O_alcohol_Csp3_tertiary',
    193: 'O_amide_prim_Csp2',
    194: 'O_amide_prim_Csp3',
    195: 'O_amide_sec_acyclic',
    196: 'O_amide_sec_acyclic_Csp2_Csp2',
    197: 'O_amide_sec_acyclic_Csp2_Csp3',
    198: 'O_amide_sec_acyclic_Csp3_Csp2',
    199: 'O_amide_sec_acyclic_Csp3_Csp3',
    200: 'O_amide_sec_cyclic_Csp2_Csp2',
    201: 'O_amide_sec_cyclic_Csp2_Csp3',
    202: 'O_amide_sec_cyclic_Csp3_Csp2',
    203: 'O_amide_sec_cyclic_Csp3_Csp3',
    204: 'O_amide_tert_C_C',
    205: 'O_arom',
    206: 'O_arom_isoxazole',
    207: 'O_arom_oxazole',
    208: 'O_carbonyl',
    209: 'O_carboxylate_Csp2',
    210: 'O_carboxylate_Csp2_not_N,O',
    211: 'O_carboxylate_Csp3',
    212: 'O_carboxylate_Csp3_not_N,O',
    213: 'O_db_carbamate',
    214: 'O_db_ester_acyclic_Csp2_Csp2',
    215: 'O_db_ester_acyclic_Csp2_Csp3',
    216: 'O_db_ester_acyclic_Csp3_Csp2',
    217: 'O_db_ester_acyclic_Csp3_Csp3',
    218: 'O_db_hydroxamate',
    219: 'O_enol',
    220: 'O_ether_acyclic_Csp2_Csp2',
    221: 'O_ether_acyclic_Csp3_Csp2',
    222: 'O_ether_acyclic_Csp3_Csp3',
    223: 'O_ether_cyclic',
    224: 'O_ketone_Csp2_Csp2',
    225: 'O_ketone_Csp3_Csp2',
    226: 'O_ketone_Csp3_Csp3',
    227: 'O_lactone',
    228: 'O_nitro',
    229: 'O_no_h_hydroxyl-amdine_amid',
    230: 'O_no_h_hydroxylamin',
    231: 'O_oh_hydroxyl-amidine',
    232: 'O_oh_hydroxylamin',
    233: 'O_phenol',
    234: 'O_phosph_on_ate_terminal',
    235: 'O_sb_carbamate',
    236: 'O_sb_ester_acyclic_Csp2_Csp2',
    237: 'O_sb_ester_acyclic_Csp2_Csp3',
    238: 'O_sb_ester_acyclic_Csp3_Csp2',
    239: 'O_sb_ester_acyclic_Csp3_Csp3',
    240: 'O_sb_hydroxamate',
    241: 'O_sulf_on_amide',
    242: 'O_sulfonamide',
    243: 'O_sulfonate',
    244: 'O_sulfone',
    245: 'O_sulfonyl',
    246: 'O_sulfoxide',
    247: 'O_urea_prim',
    248: 'O_urea_sec_Csp2',
    249: 'O_urea_sec_Csp3',
    250: 'O_urea_tert',
    251: 'O_water',
    252: 'P',
    253: 'S_arom',
    254: 'S_disulfide',
    255: 'S_sulfonamide',
    256: 'S_sulfonate',
    257: 'S_sulfone',
    258: 'S_sulfonyl',
    259: 'S_sulfoxide',
    260: 'S_thiazole',
    261: 'S_thioamide',
    262: 'S_thioether',
    263: 'S_thiol_alkyl',
    264: 'S_thiol_aryl',
    265: 'S_thiophene',
}


def get_rf_type_name(type_code, is_ligand=False):
    mapping = LIGAND_RF_TYPES if is_ligand else PROTEIN_RF_TYPES
    try:
        return mapping[int(type_code)]
    except (KeyError, ValueError, TypeError):
        return f"?{type_code}"


def format_rf_interaction_type(row):
    """Return ligand RF atom type ··· protein RF atom type."""
    l_name = get_rf_type_name(row.get('LType'), is_ligand=True)
    p_name = get_rf_type_name(row.get('PType'), is_ligand=False)
    return f"{l_name}···{p_name}"

# ============================================================
# SDF 解析：读取配体原子，返回 ["C","C","N",...]（按原子顺序）
# ============================================================
def read_sdf_elements(sdf_path):
    """读取 SDF 第一个分子的元素符号列表（按 V2000 原子块顺序）"""
    with open(sdf_path) as f:
        lines = f.readlines()

    counts_idx = None
    for i, ln in enumerate(lines):
        if ln.rstrip().endswith("V2000"):
            counts_idx = i
            break
    if counts_idx is None:
        sys.exit(f"Error: 未找到 V2000 counts line: {sdf_path}")

    natoms = int(lines[counts_idx][:3].strip())
    elements = []
    for k in range(natoms):
        atom_line = lines[counts_idx + 1 + k]
        parts = atom_line.split()
        elem = None
        for tok in parts[3:]:
            if re.fullmatch(r"[A-Za-z][A-Za-z]?", tok) and tok != "0":
                elem = tok
                break
        if elem is None:
            elem = "?"
        elements.append(elem)
    return elements


def build_latom_labels(elements):
    """
    生成 1-based 元素标签：
        ["C","N","F",...] -> ["C1","N2","F3",...]
    返回 dict: {0: "C1", 1: "N2", ...}  (key 为 0-based 索引，与 TSV 中 LAtom 对应)
    """
    labels = {}
    for i, elem in enumerate(elements):
        labels[i] = f"{elem}{i + 1}"
    return labels


# ============================================================
# TSV 解析
# ============================================================
def parse_tsv(filepath):
    rows = []
    with open(filepath, 'r') as f:
        lines = f.readlines()

    # rf-analyze writes status lines (e.g. "protein atoms: ...") and a final
    # "Total interactions: ..." line when stderr is merged into the TSV.
    # Locate the actual TSV header instead of assuming it is the first line.
    header_idx = None
    for i, line in enumerate(lines):
        fields = line.strip().split('\t')
        if fields and fields[0] == 'idx' and 'PType' in fields and 'LType' in fields:
            header_idx = i
            break
    if header_idx is None:
        sys.exit(f"Error: 未在 {filepath} 中找到包含 idx/PType/LType 的 TSV 表头")

    header = lines[header_idx].strip().split('\t')
    for line in lines[header_idx + 1:]:
        vals = line.strip().split('\t')
        if len(vals) != len(header):
            if line.strip() and not line.startswith('Total interactions:'):
                print(f"Warning: Skipping malformed line: {line.strip()}", file=sys.stderr)
            continue
        row = dict(zip(header, vals))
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


# ============================================================
# 分类规则
# ============================================================
def classify(row):
    atom_name = row['PAtomName'].upper()
    ltype = row['LType']

    # 经典氢键：蛋白侧为 N/O 供体/受体
    if atom_name in ('ND2', 'NE2', 'NH1', 'NH2', 'NZ', 'OG', 'OG1', 'OH',
                     'OD1', 'OD2', 'OE1', 'OE2'):
        if row['Distance'] <= 3.5 and row['RF'] >= 1.5:
            return 'Classical H-bond'
        elif row['Distance'] <= 3.5 and row['RF'] >= 1.0:
            return 'Weak H-bond'

    # 芳香堆积
    if atom_name in ('CE1', 'CE2', 'CZ', 'CD1', 'CD2', 'CG', 'CG1', 'CG2') \
            and ltype in (7, 29, 88, 182, 185):
        return 'Aromatic stacking' if row['RF'] >= 1.5 else 'Aromatic contact'

    # 氟相关
    if ltype in (101, 104, 244):
        return 'Fluorine-related'

    # 其余按 RF 值
    if row['RF'] >= 1.5:
        return 'Strong contact'
    elif row['RF'] >= 1.0:
        return 'Moderate contact'
    return 'Non-competitive'


# ============================================================
# 报告生成
# ============================================================
def generate_report(rows, output_file=None, latom_labels=None):
    out = sys.stdout if output_file is None else open(output_file, 'w')

    if latom_labels is None:
        latom_labels = {}

    classified = [(row, classify(row)) for row in rows]
    classified.sort(key=lambda x: x[0]['RF'], reverse=True)

    type_width = max([len("RF_Interaction_Type")]
                     + [len(format_rf_interaction_type(r)) for r in rows])
    table_width = 6 + 1 + 8 + 1 + 12 + 1 + 6 + 1 + 10 + 1 + 8 + 1 + 10 + 1 + 10 + 1 \
                  + 12 + 1 + 12 + 1 + 20 + 1 + type_width + 1 + 30

    out.write("=" * max(190, table_width) + "\n")
    out.write("RF Interaction Analysis Report\n")
    out.write(f"Total entries: {len(rows)}\n")
    if latom_labels:
        n_lig = max(latom_labels.keys()) + 1
        out.write(f"Ligand atoms (from SDF): {n_lig}\n")
    out.write("RF_Interaction_Type format: Ligand_RF_atom_type···Protein_RF_atom_type\n")
    out.write("=" * max(190, table_width) + "\n\n")

    # ---- 主表 ----
    # 新增一列 LAtomLabel 紧跟 LAtom；新增 RF_Interaction_Type 列（配体 RF 类型···蛋白 RF 类型）
    header_fmt = ("{:<6} {:<8} {:<12} {:<6} {:<10} {:<8} {:<10} {:<10} "
                  "{:<12} {:<12} {:<20} {:<" + str(type_width) + "} {:<30}")
    out.write(header_fmt.format(
        "Idx", "Residue", "PAtomName", "LAtom", "LAtomLabel", "Dist", "RelDist", "RF_total",
        "P2LAngle", "L2PAngle", "Category", "RF_Interaction_Type", "Note"
    ))
    out.write("\n" + "-" * table_width + "\n")

    for row, cat in classified:
        note = ""
        if cat == 'Fluorine-related':
            if row['PAtomName'].upper() in ('ND2', 'NE2', 'OG', 'OG1', 'OH', 'NH1', 'NH2'):
                note = "Potential H-bond? Check manually"
            else:
                note = "Hydrophobic/polar contact, no H-bond"
        elif cat.startswith('Classical H-bond'):
            note = "Strong polar anchor"
        elif cat.startswith('Aromatic stacking'):
            note = "Pi-stacking candidate"
        elif row['RelDistance'] < -0.1:
            note = "Shorter than optimal"

        latom_label = latom_labels.get(row['LAtom'], f"?{row['LAtom']}")
        rf_type = format_rf_interaction_type(row)

        row_fmt = ("{:<6} {:<8} {:<12} {:<6} {:<10} {:<8.3f} {:<+10.3f} {:<10.3f} "
                   "{:<12.1f} {:<12.1f} {:<20} {:<" + str(type_width) + "} {}\n")
        out.write(row_fmt.format(
            row['idx'],
            row['Residue'],
            row['PAtomName'],
            row['LAtom'],
            latom_label,
            row['Distance'],
            row['RelDistance'],
            row['RF'],
            row['P2LAngle'],
            row['L2PAngle'],
            cat,
            rf_type,
            note
        ))

    out.write("-" * table_width + "\n\n")

    # ---- 分类汇总 ----
    summary = defaultdict(list)
    for row, cat in classified:
        summary[cat].append(row)

    out.write("=" * 100 + "\n")
    out.write("CLASSIFICATION SUMMARY\n")
    out.write("=" * 100 + "\n")
    for cat in sorted(summary.keys(), key=lambda c: -len(summary[c])):
        entries = summary[cat]
        avg_rf = sum(r['RF'] for r in entries) / len(entries)
        out.write(f"\n{cat} ({len(entries)} entries, avg RF = {avg_rf:.2f})\n")
        for r in entries[:5]:
            lbl = latom_labels.get(r['LAtom'], f"?{r['LAtom']}")
            out.write(f"   {r['Residue']} {r['PAtomName']} -- LAtom{r['LAtom']}({lbl}): "
                      f"dist={r['Distance']:.3f}Å, RF={r['RF']:.3f}\n")
        if len(entries) > 5:
            out.write(f"   ... and {len(entries)-5} more\n")

    # ---- 关键发现 ----
    out.write("\n" + "=" * 100 + "\n")
    out.write("KEY FINDINGS\n")
    out.write("=" * 100 + "\n")

    top3 = classified[:3]
    out.write("\n1. Top 3 competitive interactions (by RF_total):\n")
    for row, cat in top3:
        lbl = latom_labels.get(row['LAtom'], f"?{row['LAtom']}")
        out.write(f"   - {row['Residue']} {row['PAtomName']} ↔ LAtom{row['LAtom']}({lbl}): "
                  f"RF={row['RF']:.2f}, dist={row['Distance']:.3f}Å, "
                  f"RelDist={row['RelDistance']:+.3f} ({cat})\n")

    fluorine_rows = [r for r, c in classified if c == 'Fluorine-related']
    if fluorine_rows:
        out.write("\n2. Fluorine interactions ({} contacts):\n".format(len(fluorine_rows)))
        for r in fluorine_rows:
            lbl = latom_labels.get(r['LAtom'], f"?{r['LAtom']}")
            out.write(f"   LAtom{r['LAtom']}({lbl}) -- {r['Residue']} {r['PAtomName']}: "
                      f"dist={r['Distance']:.3f}Å, RF={r['RF']:.3f}, "
                      f"RelDist={r['RelDistance']:+.3f}\n")
        polar_fluorine = [r for r in fluorine_rows
                          if r['PAtomName'].upper() in ('ND2', 'NE2', 'OG', 'OG1', 'OH')]
        if polar_fluorine:
            out.write("   ⚠ Some fluorine contacts involve polar protein atoms; manual inspection recommended.\n")
        else:
            out.write("   ✅ No fluorine contact involves a classical H-bond donor (N-H/O-H). "
                      "Fluorine role is hydrophobic/shape complementarity.\n")

    aromatic_rows = [r for r, c in classified if c.startswith('Aromatic')]
    if aromatic_rows:
        out.write(f"\n3. Aromatic stacking/contacts ({len(aromatic_rows)} contacts):\n")
        for r in aromatic_rows[:5]:
            lbl = latom_labels.get(r['LAtom'], f"?{r['LAtom']}")
            out.write(f"   {r['Residue']} {r['PAtomName']} ↔ LAtom{r['LAtom']}({lbl}): "
                      f"RF={r['RF']:.2f}, dist={r['Distance']:.3f}Å\n")

    caution = [r for r, c in classified if r['RelDistance'] < -0.15 and r['Distance'] < 3.0]
    if caution:
        out.write(f"\n4. ⚠ Contacts shorter than optimal (RelDist < -0.15, dist < 3.0Å):\n")
        for r in caution:
            lbl = latom_labels.get(r['LAtom'], f"?{r['LAtom']}")
            out.write(f"   {r['Residue']} {r['PAtomName']} ↔ LAtom{r['LAtom']}({lbl}): "
                      f"dist={r['Distance']:.3f}Å, RelDist={r['RelDistance']:+.3f}, RF={r['RF']:.3f}\n")

    out.write("\n" + "=" * 100 + "\n")
    out.write("Report generated by analyze_rf.py\n")
    out.write("=" * 100 + "\n")

    if output_file:
        out.close()
        print(f"Report saved to {output_file}")


# ============================================================
# 入口
# ============================================================
def main():
    parser = argparse.ArgumentParser(
        description='Generate RF interaction analysis report from TSV')
    parser.add_argument('-i', '--input', default='rf_angles.tsv',
                        help='Input TSV file (default: rf_angles.tsv)')
    parser.add_argument('-l', '--ligand', default=None,
                        help='Ligand SDF file; adds element+1-based index label next to LAtom')
    parser.add_argument('-o', '--output', default=None,
                        help='Output text file (optional; prints to stdout if omitted)')
    args = parser.parse_args()

    # 检查输入文件是否存在
    if not os.path.exists(args.input):
        print(f"Error: Input file '{args.input}' not found.", file=sys.stderr)
        parser.print_help()
        sys.exit(1)

    rows = parse_tsv(args.input)
    if not rows:
        print("No valid data found.", file=sys.stderr)
        sys.exit(1)

    latom_labels = None
    if args.ligand:
        elements = read_sdf_elements(args.ligand)
        latom_labels = build_latom_labels(elements)
        print(f"Loaded {len(elements)} ligand atoms from {args.ligand}", file=sys.stderr)

    generate_report(rows, args.output, latom_labels)

if __name__ == '__main__':
    main()
