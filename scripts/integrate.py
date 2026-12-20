"""
author:LuHan
@20220920 基本整合功能
@20260323 适配10列新格式，同时生成汇总矩阵和每个基因的单独表格
@20260328 优化：去除样本文件空行/重复，增加调试信息
@20260331 优化SNP输出格式：改为 SNP(DNA|codon|AA, DNA|codon|AA, ...)
"""
import argparse
import pandas as pd
import os
import re

# 定义列名（与输入文件表头一致）
COL_SAMPLE = "mutation_gene"
COL_SNP_DNA = "SNP_DNA_mut"
COL_SNP_CODON = "SNP_codon_mut"
COL_SNP_AA = "SNP_AA_mut"
COL_INS_STR = "short_tandem_repeat_insert"
COL_INS_INFO = "002_insert_infor"
COL_DEL_STR = "short_tandem_repeat_del"
COL_DEL_INFO = "002_del_infor"
COL_LONG_INS = "003_insert_info"
COL_LONG_DEL = "003_del_info"

def myParser():
    parser = argparse.ArgumentParser(description='Result integrate of fasta find mutation')
    parser.add_argument('-i', '--input_file_path', required=True, help='输入文件路径（目录）')
    parser.add_argument('-s', '--input_sample', required=True, help='输入样本名文件（每行一个样本名，无表头）')
    parser.add_argument('-o', '--output_result_path', required=True, help='输出文件路径（目录）')
    args = parser.parse_args()
    return args

def read_sample_list(sample_file):
    """读取样本文件，去除空行和重复，保持顺序（保留第一次出现）"""
    df = pd.read_csv(sample_file, header=None, names=['sample'])
    df = df[df['sample'].notnull() & (df['sample'].astype(str).str.strip() != '')]
    df = df.drop_duplicates(subset='sample', keep='first')
    return df['sample'].tolist()

def build_snp_str(dna_str, codon_str, aa_str):
    """
    根据DNA、codon、AA的字符串（可能含逗号分隔的多突变）构建新格式SNP字符串。
    AA 列可能是“只含错义”的紧凑列表（同义事件不占位），因此这里按密码子序号
    将 AA 标签重新对齐到对应的 DNA/codon 事件，避免标签错位。
    例如: dna="C243T,G2868T", codon="TGC81TGT,GAG956GAT", aa="E956D"
    返回: "SNP(C243T|TGC81TGT|,G2868T|GAG956GAT|E956D)"
    """
    dna_list = [x.strip() for x in dna_str.split(',')] if dna_str and dna_str != 'nan' else []
    codon_list = [x.strip() for x in codon_str.split(',')] if codon_str and codon_str != 'nan' else []
    aa_list = [x.strip() for x in aa_str.split(',')] if aa_str and aa_str != 'nan' else []

    # 以 DNA/codon 事件数为准（两者本就按位置对齐）
    max_len = max(len(dna_list), len(codon_list))
    dna_list += [''] * (max_len - len(dna_list))
    codon_list += [''] * (max_len - len(codon_list))

    # 建立 密码子序号 -> AA 标签 的映射（AA 标签内含序号，如 E956D、_225R）
    aa_by_num = {}
    for a in aa_list:
        m = re.search(r'(\d+)', a)
        if m:
            aa_by_num[int(m.group(1))] = a

    # 按每个 codon 事件的序号取回对应 AA；同义事件取不到，留空
    aligned_aa = []
    for c in codon_list:
        m = re.search(r'(\d+)', c)
        cn = int(m.group(1)) if m else None
        aligned_aa.append(aa_by_num.get(cn, ''))

    groups = [f"{d}|{c}|{a}" for d, c, a in zip(dna_list, codon_list, aligned_aa)]
    return "SNP(" + ",".join(groups) + ")"

def integrate_matrix(input_file_path, sample_list, output_result_path):
    """生成样本×基因的突变汇总矩阵（10列格式）"""
    file_list = os.listdir(input_file_path)
    gene_names = []
    for f in file_list:
        if f.endswith('.txt'):
            gene_name = f.split('_results')[0]
            gene_names.append(gene_name)
    gene_names = sorted(gene_names)

    result_df = pd.DataFrame(index=sample_list, columns=gene_names)
    result_df = result_df.fillna('')

    for f in file_list:
        if not f.endswith('.txt'):
            continue

        print(f"Processing {f} for matrix...")
        gene_name = f.split('_results')[0]

        with open(os.path.join(input_file_path, f), 'r') as single_file:
            lines = single_file.readlines()

        for i, line in enumerate(lines):
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if i == 0 and parts[0] == COL_SAMPLE:
                continue
            while len(parts) < 10:
                parts.append('')

            sample_id = parts[0]
            if sample_id not in sample_list:
                continue

            # 使用新函数构建SNP字符串
            snp_str = build_snp_str(parts[1], parts[2], parts[3])
            ins_str = f"ShortInsert(STR:{parts[4]}|infor:{parts[5]})"
            del_str = f"ShortDel(STR:{parts[6]}|infor:{parts[7]})"
            long_ins_str = f"Long_Insert({parts[8]})"
            long_del_str = f"Long_del({parts[9]})"
            result_str = snp_str + ins_str + del_str + long_ins_str + long_del_str

            result_df.loc[sample_id, gene_name] = result_str

    result_df = result_df.reindex(sample_list)
    # 更新默认填充字符串以匹配新格式
    default_cell = "SNP()ShortInsert(STR:|infor:)ShortDel(STR:|infor:)Long_Insert()Long_del()"
    result_df = result_df.fillna(default_cell)

    out_file = os.path.join(output_result_path, 'mutation_results.csv')
    result_df.to_csv(out_file, index=True, sep=',')
    print("Matrix results saved to:", out_file)
    print(f"Total samples in matrix: {len(result_df)}")
    print(f"Total genes: {len(result_df.columns)}")

def integrate_per_gene(input_file_path, sample_list, output_result_path):
    """每个基因生成一个突变频率表（10列格式）"""
    sample_set = set(sample_list)
    file_list = os.listdir(input_file_path)
    for f in file_list:
        if not f.endswith('.txt'):
            continue

        gene_name = f.split('_results')[0]
        print(f"Processing {gene_name} for per-gene table...")

        df = pd.read_csv(os.path.join(input_file_path, f), sep='\t')
        required_cols = [COL_SAMPLE, COL_SNP_AA, COL_INS_INFO, COL_DEL_INFO]
        if not all(col in df.columns for col in required_cols):
            print(f"Warning: {f} missing required columns, skipping.")
            continue

        samples_in_file = df[COL_SAMPLE].dropna().unique().tolist()
        final_samples = [s for s in sample_list if s in samples_in_file]

        # 提取突变信息
        aa_series = df[COL_SNP_AA].dropna()
        aa_muts = []
        for v in aa_series:
            aa_muts.extend(str(v).split(','))
        aa_muts = [m for m in aa_muts if m.strip()]
        aa_muts_uniq = list(set(aa_muts))
        stop_codons = [m for m in aa_muts_uniq if '_' in m]
        non_stop = [m for m in aa_muts_uniq if '_' not in m]
        aa_muts_uniq = stop_codons + non_stop

        ins_series = df[COL_INS_INFO].dropna()
        ins_muts = []
        for v in ins_series:
            ins_muts.extend(str(v).split(','))
        ins_muts = [m for m in ins_muts if m.strip()]
        ins_muts_uniq = ['insert:' + m for m in set(ins_muts)]

        del_series = df[COL_DEL_INFO].dropna()
        del_muts = []
        for v in del_series:
            del_muts.extend(str(v).split(','))
        del_muts = [m.strip() for m in del_muts if m.strip()]
        del_muts_uniq = ['del:' + m for m in set(del_muts)]

        all_muts = sorted(ins_muts_uniq + del_muts_uniq + aa_muts_uniq)

        if all_muts:
            result_df = pd.DataFrame(False, index=final_samples, columns=all_muts)
            for sample in final_samples:
                sample_rows = df[df[COL_SAMPLE] == sample]
                if sample_rows.empty:
                    continue
                for v in sample_rows[COL_SNP_AA].dropna():
                    for mut in str(v).split(','):
                        if mut and mut in aa_muts_uniq:
                            result_df.loc[sample, mut] = True
                for v in sample_rows[COL_INS_INFO].dropna():
                    for mut in str(v).split(','):
                        if mut and mut.strip():
                            result_df.loc[sample, 'insert:' + mut] = True
                for v in sample_rows[COL_DEL_INFO].dropna():
                    for mut in str(v).split(','):
                        mut = mut.strip()
                        if mut:
                            result_df.loc[sample, 'del:' + mut] = True
            result_df = result_df.astype(object).replace({True: '1', False: ''})
        else:
            result_df = pd.DataFrame(index=final_samples)

        out_file = os.path.join(output_result_path, f"{gene_name}_mutation_results.csv")
        result_df.to_csv(out_file, index=True, sep=',')
        print(f"Saved {out_file}")

if __name__ == '__main__':
    args = myParser()
    os.makedirs(args.output_result_path, exist_ok=True)
    sample_list = read_sample_list(args.input_sample)
    print(f"Loaded {len(sample_list)} unique samples from sample file.")
    integrate_matrix(args.input_file_path, sample_list, args.output_result_path)
    integrate_per_gene(args.input_file_path, sample_list, args.output_result_path)
    print("All tasks completed.")
