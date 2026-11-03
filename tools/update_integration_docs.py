"""Render the integration overview into both references, preserving API sections."""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
START = '<!-- integration-overview:start -->'
END = '<!-- integration-overview:end -->'


def main():
    for lang in ('en', 'ru'):
        ru = lang == 'ru'
        title = 'Публичные benchmark, сценарии и дескрипторы' if ru else 'Public benchmarks, scenarios and descriptors'
        body = (
            '<p>Добавлены загрузчики PoseBusters (фиксированные 308 ID), CASF-2016 (285 комплексов из авторского зеркала) и пяти полных targets DUDE-Z. '
            'PDBFixer/OpenMM подготавливает рецептор при pH 7,4; RDKit канонизирует таутомер без переноса эталонных координат. '
            'DG/UFF и докинг выполняет Rust-ядро. Рецептор фиксирован; неподдерживаемые металлы/типы пропускаются с причиной. '
            'Считаются Top-1/5/10 RMSD без выравнивания (пороги 2,5 и 2 Å), полные PoseBusters-проверки, ROC AUC и EF1/EF5. '
            'Пропуски и ошибки входят в знаменатель; метрики и фактическое покрытие приведены в отчёте.</p>'
            '<p>Реестр содержит 21 исполняемый сценарий и 10 направлений реализации. Доступны молекулярные 2D/3D-дескрипторы RDKit, '
            'контакты комплексов, разложение docking score, reaction fingerprints и изменения mapped-связей, анализ входных спектров, '
            'TON/TOF, Arrhenius Ea и энергии реакций из заданных данных. PubChem/ChEMBL возвращают источники, условия и отдельные assay-записи. '
            'В перечне 131 дескрипторной позиции отсутствие модели или исходных данных отмечено явно; генерации спектров и TS нет.</p>'
            '<p>Конвертер SDF/MOL/MOL2/XYZ/PDB/SMILES/InChI/CML пишет хеши, потери и проверку идентичности. '
            'PDBQT читается с точным молекулярным шаблоном; подготовка с торсионным деревом выполняется отдельным native workflow. '
            'Внешние RDKit MMFF94/MMFF94s/UFF не подменяют ограниченный native UFF, используемый в benchmark.</p>'
            if ru else
            '<p>Loaders cover the fixed 308-ID PoseBusters set, 285 CASF-2016 complexes from an attributed author mirror, and five full DUDE-Z targets. '
            'PDBFixer/OpenMM prepares receptors at pH 7.4; RDKit canonicalizes tautomers without reference-coordinate initialization. '
            'Native Rust DG/UFF and docking use a fixed receptor; unsupported metals/types produce explicit skips. '
            'Metrics include unaligned symmetry-aware Top-1/5/10 RMSD (2.5 and 2 Å thresholds), full PoseBusters checks, ROC AUC and EF1/EF5. '
            'Failures and skips remain in the denominator. The report records measured coverage and limitations.</p>'
            '<p>The registry contains 21 executable scenarios and 10 future increments. External RDKit molecular 2D/3D descriptors, complex contacts, '
            'docking score components, reaction fingerprints/mapped bond changes, input-spectrum analysis, TON/TOF, Arrhenius Ea and reaction energies '
            'from attributed inputs are available. PubChem/ChEMBL preserve sources, conditions and individual assay records. '
            'The 131-row descriptor inventory explicitly marks missing models/data; structure-to-spectrum prediction and TS calculations are absent.</p>'
            '<p>SDF/MOL/MOL2/XYZ/PDB/SMILES/InChI/CML conversion produces hashes, loss reports and identity checks. '
            'PDBQT input requires an exact molecular template; native ligand preparation assigns charges and torsion trees. '
            'External RDKit MMFF94/MMFF94s/UFF optimization is separate from the limited native UFF used in benchmarks.</p>'
        )
        links = '<p><a href="../../BENCHMARK_REPORT.md">Benchmark report</a> · <a href="../../benchmarks/README.md">Benchmark protocol / commands</a> · <a href="../scenarios-and-descriptors.md">Scenario map / descriptors / conversion</a> · <a href="../user-scenarios.json">Executable registry</a> · <a href="../descriptor-registry.json">Descriptor registry</a> · <a href="../conversion-registry.json">Conversion registry</a></p>'
        block = START + '\n<h2 id="integration-workflows">17. ' + title + '</h2>\n' + body + links + '\n' + END
        path = ROOT / f'docs/{lang}/index.html'
        text = path.read_text(encoding='utf-8')
        if 'href="#integration-workflows"' not in text:
            pos = text.index('</ul>', text.index('href="#molecular-fields"'))
            text = text[:pos] + '<li><a href="#integration-workflows">17. ' + title + '</a></li>\n' + text[pos:]
        if START in text:
            text = re.sub(re.escape(START) + r'.*?' + re.escape(END), lambda _: block, text, flags=re.S)
        else:
            text = text.replace('<hr>\n<footer>', block + '\n<hr>\n<footer>')
        path.write_text(text, encoding='utf-8')


if __name__ == '__main__':
    main()
