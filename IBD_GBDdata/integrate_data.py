#!/usr/bin/env python3
"""
整合多个IBD数据集的脚本
统一数据格式并处理重复的control样本
"""

import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

def load_csv_dataset(data_file, meta_file, study_name, country):
    """加载CSV格式的数据集"""
    print(f"正在加载 {study_name}...")
    
    # 读取数据
    data = pd.read_csv(data_file, index_col=0)
    meta = pd.read_csv(meta_file)
    
    # 确保sample_id匹配
    data.columns = [col.strip('"') for col in data.columns]
    meta['sample_id'] = meta['sample_id'].astype(str).str.strip('"')
    
    # 只保留同时存在于data和meta中的样本
    common_samples = set(data.columns) & set(meta['sample_id'])
    data = data[list(common_samples)]
    meta = meta[meta['sample_id'].isin(common_samples)].copy()
    
    # 添加study和country信息
    meta['study'] = study_name
    meta['country'] = country
    
    # 标准化disease列
    if 'disease' in meta.columns:
        meta['disease'] = meta['disease'].str.upper()
        meta['group'] = meta['disease'].map({'IBD': 'IBD', 'HEALTHY': 'Control', 'CONTROL': 'Control', 'NC': 'Control'})
    elif 'study_condition' in meta.columns:
        meta['group'] = meta['study_condition'].map({
            'IBD': 'IBD',
            'control': 'Control',
            'healthy': 'Control',
            'NC': 'Control', 'nc': 'Control'
        })
    
    # 处理disease_subtype
    if 'disease_subtype' in meta.columns:
        meta['disease_subtype'] = meta['disease_subtype'].fillna('')
    else:
        meta['disease_subtype'] = ''
    
    return data, meta

def load_txt_dataset(txt_file, study_name, country, group_col_idx=1, group_col_name=None):
    """加载TXT格式的数据集
    格式: 第一列是样本ID,第二列是group(或group2等),第三列开始是物种数据
    group_col_name: 若提供(如'group2'),按列名取分组列;否则按 group_col_idx 取第二列
    """
    print(f"正在加载 {txt_file}...")
    
    df = pd.read_csv(txt_file, sep='\t', index_col=0)
    sample_ids = df.index

    if group_col_name and group_col_name in df.columns:
        group_col = df[group_col_name]
        species_cols = [c for c in df.columns if c != group_col_name]
        species_data = df[species_cols].T
    else:
        group_col = df.iloc[:, group_col_idx - 1]
        species_data = df.iloc[:, group_col_idx:].T
    species_data.columns = sample_ids
    species_data.index.name = 'species'

    meta = pd.DataFrame({
        'sample_id': sample_ids,
        'study': study_name,
        'country': country,
        'group': group_col.values
    })

    raw_upper = group_col.astype(str).str.strip().str.upper()
    # 用 .values 避免 index 对齐：meta 是 0,1,2..，raw_upper 是 sample_id，对齐会全变 NaN
    meta['group'] = raw_upper.map({
        'CD': 'IBD', 'UC': 'IBD', 'IBD': 'IBD',
        'CONTROL': 'Control', 'CONTROLS': 'Control', 'HEALTHY': 'Control', 'NC': 'Control'
    }).fillna('Unknown').values

    meta['disease_subtype'] = raw_upper.map({
        'CD': 'CD', 'UC': 'UC',
        'UNDETERMINED_COLITIS': 'undetermined_colitis'
    }).fillna('').values

    return species_data, meta

def integrate_all_data():
    """整合所有数据集"""
    
    base_dir = Path(__file__).parent
    
    all_data = []
    all_meta = []
    
    # 1. CSV格式的数据集
    csv_datasets = [
        ('HallAB_2017-data.csv', 'HallAB_2017-meta.csv', 'HallAB_2017', 'USA'),
        ('HMP_2019_ibdmdb-data.csv', 'HMP_2019_ibdmdb-meta.csv', 'HMP_2019_ibdmdb', 'USA'),
        ('IjazUZ_2017-data.csv', 'IjazUZ_2017-meta.csv', 'IjazUZ_2017', 'GBR'),
        ('NielsenHB_2014-data.csv', 'NielsenHB_2014-meta.csv', 'NielsenHB_2014', 'DNK'),  # 包含DNK和ESP
        ('VilaAV_2018-data.csv', 'VilaAV_2018-meta.csv', 'VilaAV_2018', 'NLD'),
        ('LifeLinesDeep_2016-data.csv', 'LifeLinesDeep_2016-meta.csv', 'LifeLinesDeep_2016', 'NLD'),
    ]
    
    for data_file, meta_file, study_name, country in csv_datasets:
        data_path = base_dir / data_file
        meta_path = base_dir / meta_file
        
        if data_path.exists() and meta_path.exists():
            try:
                data, meta = load_csv_dataset(data_path, meta_path, study_name, country)
                all_data.append(data)
                all_meta.append(meta)
            except Exception as e:
                print(f"错误: 无法加载 {study_name}: {e}")
        else:
            print(f"警告: 文件不存在 {data_file} 或 {meta_file}")
    
    # 2. TXT格式 - AUS（分组列名为 group2，按列名读取以保证 CD→phenotype=CD）
    aus_file = base_dir / 'AUS_merged_abundance_table_species_CD98_Controls81.txt'
    if aus_file.exists():
        try:
            species_data, meta = load_txt_dataset(aus_file, 'AUS', 'AUS', group_col_name='group2')
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 AUS: {e}")
    
    # 3. TXT格式的数据集 - HK (需要处理重复的control)
    hk_cd_file = base_dir / 'HK_CD_species_table174CD_118CONTROL.txt'
    hk_uc_file = base_dir / 'HK_UCcohort_205UC_118CONTROL.txt'
    
    hk_control_samples = set()  # 用于跟踪control样本
    
    if hk_cd_file.exists():
        try:
            species_data, meta = load_txt_dataset(hk_cd_file, 'HK', 'CHN', group_col_idx=1)
            
            # 记录control样本
            control_mask = meta['group'] == 'Control'
            hk_control_samples.update(set(meta.loc[control_mask, 'sample_id']))
            
            # 设置disease_subtype
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'CD'
            
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 HK_CD: {e}")
    
    if hk_uc_file.exists():
        try:
            species_data, meta = load_txt_dataset(hk_uc_file, 'HK', 'CHN', group_col_idx=1)
            
            # 只保留UC样本,跳过重复的control
            keep_mask = (~meta['sample_id'].isin(hk_control_samples)) | (meta['group'] == 'IBD')
            species_data = species_data.loc[:, meta.loc[keep_mask, 'sample_id']]
            meta = meta.loc[keep_mask].copy()
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'UC'
            
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 HK_UC: {e}")
    
    # 4. TXT格式的数据集 - PRJNA400072 (PRISM, 需要处理重复的control)
    prjna_uc_file = base_dir / 'PRJNA400072-PRISM_53UC_34Control.txt'
    prjna_cd_file = base_dir / 'PRJNA400072-PRISM_68CD_34control.txt'
    
    prjna_control_samples = set()
    
    if prjna_uc_file.exists():
        try:
            species_data, meta = load_txt_dataset(prjna_uc_file, 'PRJNA400072-PRISM', 'USA', group_col_idx=1)
            
            # 记录control样本
            control_mask = meta['group'] == 'Control'
            prjna_control_samples.update(set(meta.loc[control_mask, 'sample_id']))
            
            # 设置disease_subtype
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'UC'
            
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJNA_UC: {e}")
    
    if prjna_cd_file.exists():
        try:
            species_data, meta = load_txt_dataset(prjna_cd_file, 'PRJNA400072-PRISM', 'USA', group_col_idx=1)
            
            # 跳过重复的control
            keep_mask = ~meta['sample_id'].isin(prjna_control_samples)
            species_data = species_data.loc[:, meta.loc[keep_mask, 'sample_id']]
            meta = meta.loc[keep_mask].copy()
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'CD'
            
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJNA_CD: {e}")
    
    # 5. TXT格式的数据集 - PRJNA429990和PRJEB15371 (CHN)
    prjna_guangzhou_file = base_dir / 'PRJNA429990-guangzhou_25UC_41CD_15Control.txt'
    prjeb_guangdong_file = base_dir / 'PRJEB15371-guangdong_48CD_54Control.txt'
    
    if prjna_guangzhou_file.exists():
        try:
            species_data, meta = load_txt_dataset(prjna_guangzhou_file, 'PRJNA429990-guangzhou', 'CHN', group_col_idx=1)
            # disease_subtype已经在load_txt_dataset中设置
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJNA429990: {e}")
    
    if prjeb_guangdong_file.exists():
        try:
            species_data, meta = load_txt_dataset(prjeb_guangdong_file, 'PRJEB15371-guangdong', 'CHN', group_col_idx=1)
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'CD'
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJEB15371: {e}")
    
    # 6. TXT格式 - PRJNA400072 Netherlands (20CD+22control 与 23UC+22control，control 重复需去重)
    nld_cd_file = base_dir / 'PRJNA400072-Netherland_20CD_22control.txt'
    nld_uc_file = base_dir / 'PRJNA400072-Netherland_23UC_22Control.txt'
    nld_control_samples = set()
    if nld_cd_file.exists():
        try:
            species_data, meta = load_txt_dataset(nld_cd_file, 'PRJNA400072-Netherland', 'NLD', group_col_idx=1)
            control_mask = meta['group'] == 'Control'
            nld_control_samples.update(set(meta.loc[control_mask, 'sample_id']))
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'CD'
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJNA400072-Netherland CD: {e}")
    if nld_uc_file.exists():
        try:
            species_data, meta = load_txt_dataset(nld_uc_file, 'PRJNA400072-Netherland', 'NLD', group_col_idx=1)
            keep_mask = (~meta['sample_id'].isin(nld_control_samples)) | (meta['group'] == 'IBD')
            species_data = species_data.loc[:, meta.loc[keep_mask, 'sample_id']]
            meta = meta.loc[keep_mask].copy()
            meta.loc[meta['group'] == 'IBD', 'disease_subtype'] = 'UC'
            all_data.append(species_data)
            all_meta.append(meta)
        except Exception as e:
            print(f"错误: 无法加载 PRJNA400072-Netherland UC: {e}")
    
    # 合并所有数据
    print("\n正在合并数据...")
    
    if not all_data:
        print("错误: 没有数据可合并")
        return None, None
    
    # 合并abundance数据
    # 统一物种名称(转换为字符串并去除空格)
    for i, data in enumerate(all_data):
        all_data[i].index = all_data[i].index.astype(str).str.strip()
        all_data[i].columns = all_data[i].columns.astype(str).str.strip()
    
    # 合并所有abundance表
    merged_data = pd.concat(all_data, axis=1, join='outer', sort=False)
    merged_data = merged_data.fillna(0)
    
    # 合并metadata
    merged_meta = pd.concat(all_meta, ignore_index=True)
    merged_meta['sample_id'] = merged_meta['sample_id'].astype(str).str.strip()
    
    # 确保 sample_id 匹配，且 data 与 meta 一一对应（不同研究可能有重复 sample_id）
    # 按“首次出现顺序”保留列，与 concat 顺序一致
    cols_first_occurrence = list(dict.fromkeys(merged_data.columns))
    common_samples = set(cols_first_occurrence) & set(merged_meta['sample_id'])
    common_ordered = [c for c in cols_first_occurrence if c in common_samples]
    merged_data = merged_data[common_ordered]
    # meta 按 sample_id 去重，保留首次出现（与上面“首次出现”的 data 列对应）
    merged_meta = merged_meta[merged_meta['sample_id'].isin(common_samples)].drop_duplicates(subset='sample_id', keep='first').copy()
    
    # 按 data 列顺序对齐 meta（此时 meta 每 sample_id 仅一行）
    merged_meta = merged_meta.set_index('sample_id')
    merged_meta = merged_meta.loc[merged_data.columns]
    
    # 创建简洁的metadata，保留关键列并确保每个样本都有明确的 CD/UC/Control 信息
    clean_meta = pd.DataFrame({
        'sample_id': merged_meta.index,
        'study': merged_meta['study'],
        'country': merged_meta['country'],
        'group': merged_meta['group'],
        'disease_subtype': merged_meta.get('disease_subtype', pd.Series([''] * len(merged_meta), index=merged_meta.index))
    })
    if 'disease_subtype' in merged_meta.columns:
        clean_meta['disease_subtype'] = merged_meta['disease_subtype'].fillna('').astype(str).str.strip()
    else:
        clean_meta['disease_subtype'] = ''
    
    # 统一 CD/UC/Control：每个样本都有 phenotype 列（CD / UC / Control）
    def _phenotype(row):
        if row['group'] == 'Control':
            return 'Control'
        if row['group'] == 'IBD' and row['disease_subtype'] in ('CD', 'UC'):
            return row['disease_subtype']
        return row['disease_subtype'] or 'Unknown'
    clean_meta['phenotype'] = clean_meta.apply(_phenotype, axis=1)

    # 删除 undetermined_colitis 样本
    keep = clean_meta['phenotype'] != 'undetermined_colitis'
    n_drop = (~keep).sum()
    if n_drop > 0:
        clean_meta = clean_meta[keep].copy()
        merged_data = merged_data[clean_meta.index]
        print(f"\n已排除 phenotype=undetermined_colitis 的样本: {n_drop} 个")
    
    # 添加其他可能有用的列(如果存在)
    optional_cols = ['age', 'age_category', 'gender', 'BMI', 'subject_id']
    for col in optional_cols:
        if col in merged_meta.columns:
            clean_meta[col] = merged_meta[col]
    
    clean_meta = clean_meta.set_index('sample_id')
    
    print(f"\n整合完成!")
    print(f"总样本数: {len(merged_data.columns)}")
    print(f"总物种数: {len(merged_data.index)}")
    print(f"\n分组统计 (group):")
    print(clean_meta['group'].value_counts())
    print(f"\nCD/UC/Control 统计 (phenotype，所有样本均有对应信息):")
    print(clean_meta['phenotype'].value_counts())
    print(f"\n国家统计:")
    print(clean_meta['country'].value_counts())
    print(f"\n各国 CD/UC/Control 情况 (country × phenotype):")
    # 使用 .values 避免 sample_id 重复导致 crosstab 内部 reindex 报错
    country_phenotype = pd.crosstab(
        clean_meta['country'].values,
        clean_meta['phenotype'].values,
        margins=True, margins_name='合计'
    )
    print(country_phenotype)
    print(f"\n研究统计:")
    print(clean_meta['study'].value_counts())
    
    # 保存各国 CD/UC/Control 汇总表，供单独查看
    clean_meta._country_phenotype_table = country_phenotype
    return merged_data, clean_meta


def _extract_species_from_taxa(taxa_series):
    """从 taxa 路径提取物种名（最后一段 s__xxx）"""
    def extract(s):
        if pd.isna(s) or '|' not in str(s):
            return str(s).strip()
        parts = str(s).strip().split('|')
        for p in reversed(parts):
            if p.startswith('s__'):
                return p.replace('s__', '', 1)
        return parts[-1].replace('s__', '', 1) if parts else str(s)
    return taxa_series.map(extract)


def merge_metadata_common(meta, csv_path):
    """将 2_metadata_common.csv 的列合并到 meta（按 sample_id = sample），只添加 meta 中不存在的列"""
    path = Path(csv_path)
    if not path.exists():
        print(f"  跳过: {path} 不存在")
        return meta
    common = pd.read_csv(path)
    common['sample_id'] = common['sample'].astype(str).str.strip()
    # 只保留 meta 中不存在的列（避免覆盖 group/country/study/phenotype 等）
    extra_cols = [c for c in common.columns if c not in ('sample',) and c not in meta.columns]
    if not extra_cols:
        return meta
    merge_cols = ['sample_id'] + extra_cols
    # 去重列名（CSV 可能含重复列名），再按 sample_id 去重
    common_sub = common[[c for c in merge_cols if c in common.columns]].copy()
    common_sub = common_sub.loc[:, ~common_sub.columns.duplicated()]
    common_sub = common_sub.drop_duplicates(subset='sample_id', keep='first').set_index('sample_id')
    meta = meta.reset_index()
    meta = meta.merge(common_sub, left_on='sample_id', right_index=True, how='left')
    meta = meta.set_index('sample_id')
    print(f"  已合并 2_metadata_common：添加列 {extra_cols}")
    return meta


def merge_public_abundance(data, csv_path):
    """将 3_public_relative_abundance.csv 合并到 abundance 表：新增样本列，物种按 s__ 对齐"""
    path = Path(csv_path)
    if not path.exists():
        print(f"  跳过: {path} 不存在")
        return data, []
    pub = pd.read_csv(path, index_col=0)
    pub.index = _extract_species_from_taxa(pd.Series(pub.index))
    pub.index.name = data.index.name if data.index.name else 'species'
    new_samples = [c for c in pub.columns if c not in data.columns]
    if not new_samples:
        print(f"  3_public 无新样本可合并")
        return data, []
    pub_sub = pub[new_samples]
    merged = pd.concat([data, pub_sub], axis=1, join='outer').fillna(0)
    print(f"  已合并 3_public_relative_abundance：新增 {len(new_samples)} 个样本")
    return merged, new_samples


def add_meta_rows_for_new_samples(meta, new_sample_ids, common_path):
    """为 3_public 新增的样本从 2_metadata_common 补充 meta 行"""
    path = Path(common_path)
    if not path.exists() or not new_sample_ids:
        return meta
    common = pd.read_csv(path)
    common['sample_id'] = common['sample'].astype(str).str.strip()
    new_set = set(new_sample_ids)
    extra = common[common['sample_id'].isin(new_set)].copy()
    if extra.empty:
        return meta
    extra = extra.drop_duplicates(subset='sample_id', keep='first')
    # 映射为与 meta 一致的列
    extra['study'] = extra.get('study_name', extra.get('project', 'Public'))
    extra['country'] = extra['country'].fillna('Unknown')
    # 2_metadata_common 中 disease 常为 "healthy"(小写)、disease_subtype 为 "NC"，均视为 Control
    disease_val = extra.get('disease', pd.Series('', index=extra.index)).astype(str).str.strip()
    subtype_val = extra.get('disease_subtype', pd.Series('', index=extra.index)).astype(str).str.strip()
    extra['group'] = disease_val.map({
        'IBD': 'IBD', 'Control': 'Control', 'control': 'Control',
        'Healthy': 'Control', 'healthy': 'Control', 'NC': 'Control', 'nc': 'Control'
    })
    # 未匹配时：若 disease_subtype 为 NC 则视为 Control
    extra['group'] = extra['group'].fillna(subtype_val.map({'NC': 'Control', 'nc': 'Control'})).fillna('Unknown')
    extra['disease_subtype'] = extra.get('disease_subtype', '').fillna('')
    extra['phenotype'] = extra.apply(
        lambda r: 'Control' if r['group'] == 'Control' else (r['disease_subtype'] if r['disease_subtype'] in ('CD', 'UC') else (r['disease_subtype'] or 'Unknown')),
        axis=1
    )
    cols = [c for c in meta.columns if c in extra.columns]
    cols = ['sample_id', 'study', 'country', 'group', 'disease_subtype', 'phenotype'] + [c for c in cols if c not in ('sample_id', 'study', 'country', 'group', 'disease_subtype', 'phenotype')]
    cols = [c for c in cols if c in extra.columns]
    meta_extra = extra[cols].set_index('sample_id')
    meta = pd.concat([meta, meta_extra], axis=0)
    print(f"  已为 {len(meta_extra)} 个新样本补充 metadata")
    return meta


def build_final_metadata(meta):
    """最终 metadata 仅保留 4 列：sample_id, IBD/Control, UC/CD, Region；NC 视为 Control"""
    m = meta.copy()
    # NC 统一为 Control
    if 'group' in m.columns:
        m['group'] = m['group'].replace({'NC': 'Control'})
    ibd_control = m['group'] if 'group' in m.columns else pd.Series(index=m.index)
    # UC/CD：IBD 为 CD 或 UC，Control 为空
    if 'phenotype' in m.columns and 'group' in m.columns:
        uc_cd = m.apply(lambda r: r['phenotype'] if r['group'] == 'IBD' and r['phenotype'] in ('CD', 'UC') else '', axis=1)
    elif 'disease_subtype' in m.columns and 'group' in m.columns:
        uc_cd = m.apply(lambda r: r['disease_subtype'] if r['group'] == 'IBD' and r['disease_subtype'] in ('CD', 'UC') else '', axis=1)
    else:
        uc_cd = pd.Series('', index=m.index)
    region = m['country'] if 'country' in m.columns else pd.Series('', index=m.index)
    out = pd.DataFrame({
        'sample_id': m.index,
        'IBD/Control': ibd_control.values,
        'UC/CD': uc_cd.values,
        'Region': region.values
    })
    out = out.set_index('sample_id')
    return out


if __name__ == '__main__':
    data, meta = integrate_all_data()
    
    if data is not None and meta is not None:
        output_dir = Path(__file__).parent
        meta_path = output_dir / '2_metadata_common.csv'
        ab_path = output_dir / '3_public_relative_abundance.csv'

        # 1) 合并 2_metadata_common 到 meta
        meta = merge_metadata_common(meta, meta_path)

        # 2) 合并 3_public_relative_abundance 到 data，并给新样本补 meta
        data, new_sample_ids = merge_public_abundance(data, ab_path)
        if new_sample_ids:
            meta = add_meta_rows_for_new_samples(meta, new_sample_ids, meta_path)
        # 只保留 data 与 meta 共有的样本
        common = data.columns.intersection(meta.index)
        data = data[list(common)]
        meta = meta.loc[common]

        # 最终 metadata 仅 4 列：sample_id, IBD/Control, UC/CD, Region（NC 已视为 Control）
        final_meta = build_final_metadata(meta)

        # 保存 abundance 与 metadata
        data.to_csv(output_dir / 'integrated_abundance_table.csv')
        final_meta.to_csv(output_dir / 'integrated_metadata.csv')

        # 3) 生成 integrated_IBD_data：每行一样本，前 4 列 meta + 物种丰度
        ibd_data = final_meta.join(data.T, how='inner')
        ibd_data.to_csv(output_dir / 'integrated_IBD_data.csv')

        # 各国 CD/UC/Control 汇总（Region × Control/CD/UC）
        phenotype_show = final_meta.apply(
            lambda r: 'Control' if r['IBD/Control'] == 'Control' else r['UC/CD'], axis=1
        )
        country_phenotype = pd.crosstab(
            final_meta['Region'].values, phenotype_show.values,
            margins=True, margins_name='合计'
        )
        country_phenotype.to_csv(output_dir / 'country_CD_UC_Control_summary.csv', encoding='utf-8-sig')
        print(f"\n结果已保存到:")
        print(f"  - {output_dir / 'integrated_abundance_table.csv'}")
        print(f"  - {output_dir / 'integrated_metadata.csv'}")
        print(f"  - {output_dir / 'integrated_IBD_data.csv'}")
        print(f"  - {output_dir / 'country_CD_UC_Control_summary.csv'} (各国 CD/UC/Control 情况)")
