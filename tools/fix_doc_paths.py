"""收尾：清理主文档中残留的旧目录名/旧文件名（可重复运行）。"""
from pathlib import Path

DOCS = {
    'README.md': [
        ('V4.1 物理降阶模型 + `data1210` BBD 设计数据集',
         'V4.1 物理降阶模型 + BBD 设计数据集（`src/v41` + `data/v41`）'),
        ('> - `data1210/` 下全部记录的数据来源标记为',
         '> - `data/v41/`、`data/v40/`、`data/legacy/` 下全部记录的数据来源标记为'),
        ('## 3. `data1210` 数据集设计', '## 3. 数据集设计（V4.1 BBD）'),
        ('归档数据：v4bbd 三套', '归档数据：v4.0 BBD 三套'),
    ],
    'PROJECT_MAP.md': [
        ('旧数据集（v4bbd 三套', '旧数据集（v4.0 BBD 三套'),
        ('`HVAC_V41_完整代码与审计.zip`', '`hvac_v41_code_and_audit.zip`'),
    ],
    'docs/07_design_dataset_v4.md': [
        ('## 11. 已生成文件（`data1210/`）', '## 11. 已生成文件（代码见 `src/`，数据见 `data/`）'),
    ],
    'docs/09_design_notes_v3.md': [
        ('| 文件（`data1210_run/` 或 `data1210/`） | 内容 |', '| 文件 | 内容 |'),
        ('`data1210/geometry_volute_tongue.png/.svg`', '`results/figures/geometry_volute_tongue.png/.svg`'),
        ('`data1210/08_design_printed_impeller.md`', '`docs/08_design_printed_impeller.md`'),
    ],
    'analysis/plot_compare.py': [
        ('"""v4bbd 数据集对比图', '"""v4.0 BBD 数据集对比图'),
    ],
}


def main() -> None:
    for path, pairs in DOCS.items():
        p = Path(path)
        if not p.is_file():
            print('skip (missing):', path)
            continue
        s = p.read_text(encoding='utf-8')
        o = s
        for a, b in pairs:
            s = s.replace(a, b)
        if s != o:
            p.write_text(s, encoding='utf-8', newline='')
            print('updated', path)
        else:
            print('nochange', path)


if __name__ == '__main__':
    main()
