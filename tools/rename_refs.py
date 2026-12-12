"""一次性脚本：把全仓库文档/代码中的旧文件名替换为新命名（可重复运行）。"""
import glob
import os
import re

REPL = {
    # 模块 / 脚本
    'hvac_noise_generator_v41': 'hvac_generator_v41',
    'hvac_noise_generator_v4': 'hvac_generator_v40',
    'hvac_noise_generator': 'hvac_generator_proto',
    'hvac_study_v41bbd': 'hvac_study_v41_bbd',
    'hvac_study_v4bbd': 'hvac_study_v40_bbd',
    'hvac_study_configA': 'hvac_study_proto_config_a',
    'hvac_study_impeller': 'hvac_study_proto_impeller',
    'hvac_study_A': 'hvac_study_proto_a',
    'hvac_study_v4.py': 'hvac_study_proto_v4.py',
    'export_v42_tables': 'export_tables_v42',
    'organize_v43': 'export_tables_v43',
    'hvac_v43.py': 'hvac_generator_v43.py',
    'hvac_v42.py': 'hvac_generator_v42.py',
    'hvac_v4.py': 'hvac_generator_v4.py',
    'import hvac_v4': 'import hvac_generator_v4',
    'import hvac_v42 as': 'import hvac_generator_v42 as',
    'audit_v41.py': 'hvac_audit_v41.py',
    'full_audit.txt': 'hvac_audit_v41_full.txt',
    'smoke_audit.txt': 'hvac_audit_v41_smoke.txt',
    # 文档
    '01_v3审查.md': '01_review_v3.md',
    '02_v4完整方案.md': '02_plan_dataset_v4.md',
    '03_实测文献与验证.md': '03_literature_and_validation.md',
    '04_v43_麦克风采集链路.md': '04_mic_chain_v43.md',
    '审计结果_分享版.md': '05_audit_summary.md',
    'v3_original.md': '06_manuscript_v3_original.md',
    '完整数据方案_3D打印叶轮版.md': '08_design_printed_impeller.md',
    '完整数据方案.md': '07_design_dataset_v4.md',
    '完整方案说明_v3.md': '09_design_notes_v3.md',
    'HVAC_V4_物理审查与最终代码方案.md': '10_review_v4_physics.md',
    'HVAC_V41_物理模型审查与改进方案.docx': '12_review_v41_physics.docx',
    'HVAC 噪声合成数据集方案说明（方案A）.docx': '11_plan_dataset_planA.docx',
    'HVAC鼓风机噪声研究方案_v4.0_审查及最终方案.docx': '13_plan_blower_noise_v40.docx',
    'README_使用说明.md': 'README.md',
    'DATASET_SHA256.txt': 'checksums_v40_dataset.txt',
    '汽车HVAC_60台总成_84工况_入口压力和流量.xlsx': 'hvac_60units_84cond_inlet_flow.xlsx',
    # 数据
    'Dataset_Package_v1.zip': 'dataset_v41_public_v1.zip',
    'Dataset_Package': 'dataset_v41_public',
    '字段说明.md': 'field_dictionary_zh.md',
    'v41_couple_trim6': 'v41_coupled_trim6',
    'v41_couple_trim4': 'v41_coupled_trim4',
    'v41_nocouple': 'v41_nocoupled',
    'v41_couple': 'v41_coupled_trim0',
    'v4bbd_dataset_tuned6': 'v40_bbd_tuned6',
    'v4bbd_dataset_tuned': 'v40_bbd_tuned',
    'v4bbd_dataset': 'v40_bbd',
    'v4_smoke': 'v40_smoke',
    'v4_2_reference_full': 'v42_reference_full',
    'v4_3_reference_full': 'v43_reference_full',
    'v4_3_narrowband': 'v43_narrowband',
    'v4_3_tables': 'v43_tables',
    'printed_impeller_doe60.csv': 'doe_impeller_lhs60.csv',
    'printed_variants_boxbehnken.csv': 'doe_impeller_bbd.csv',
    'sample_doe_25.csv': 'doe_sample_25.csv',
    # 图
    'fig_cmp_modes.png': 'cmp_modes_v40.png',
    'fig_cmp_impellers.png': 'cmp_impellers_v40.png',
    'fig_cmp_bases.png': 'cmp_bases_v40.png',
    'fig_spectrum_Aweight.png': 'spectrum_Aweight_v40.png',
    'fig_spectrum_impellers.png': 'spectrum_impellers_v40.png',
    'fig_spectrum_speeds.png': 'spectrum_speeds_v40.png',
    'fig_trim6_2cond_A.png': 'spectrum_trim6_2cond_A.png',
    'fig_trim6_2cond.png': 'spectrum_trim6_2cond_Z.png',
    'fig_volute_tongue': 'geometry_volute_tongue',
    '实测转速趋势对照.png': 'speed_trend_v40_vs_measured.png',
}

ORDER = sorted(REPL, key=len, reverse=True)


def fix(path: str) -> int:
    with open(path, encoding='utf-8') as fh:
        src = fh.read()
    out = src
    for key in ORDER:
        if key == 'audit_v41.py':
            out = re.sub(r'(?<!hvac_)audit_v41\.py', REPL[key], out)
        else:
            out = out.replace(key, REPL[key])
    if out != src:
        with open(path, 'w', encoding='utf-8', newline='') as fh:
            fh.write(out)
        return sum(1 for a, b in zip(src.splitlines(), out.splitlines()) if a != b)
    return -1


def main() -> None:
    files = ['README.md', 'PROJECT_MAP.md']
    files += glob.glob('docs/*.md') + glob.glob('docs/中间产物/*.md')
    files += glob.glob('src/**/*.py', recursive=True) + glob.glob('src/**/*.md', recursive=True)
    files += glob.glob('analysis/*.py')
    total = 0
    for f in files:
        if not os.path.isfile(f):
            continue
        n = fix(f)
        if n >= 0:
            total += 1
            print(f'{n:4d} lines  {f}')
    print(f'== {total} files updated')


if __name__ == '__main__':
    main()
