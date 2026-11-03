"""Render the reviewed capability-family inventory into both HTML references.

Run from any directory: python tools/build_registry.py
Edit docs/library-registry.json, then regenerate. This is a family-level map,
not an assertion of complete upstream API coverage or binary compatibility.
"""
from pathlib import Path
import html
import json
import re

ROOT = Path(__file__).resolve().parents[1]
START = '<!-- library-registry:start -->'
END = '<!-- library-registry:end -->'


def render(data, lang):
    ru = lang == 'ru'
    esc = html.escape
    out = [START, '<h2 id="library-registry">13. ' + ('Реестр библиотек и пробелов' if ru else 'Library capability and gap registry') + '</h2>']
    out.append('<p>' + esc(data['scope'][lang]) + '</p>')
    out.append('<p>' + ('Дата проверки источников: ' if ru else 'Sources reviewed: ') + data['reviewed'] + '. ' +
               ('Native-покрытие и внешние Python-адаптеры указаны отдельно. «Частично» не означает эквивалентность upstream API. RDKit, Open Babel и PDBFixer/OpenMM проверены на Windows; GPU и другие платформы не проверены.' if ru else
                'Native coverage and external Python adapters are listed separately. Partial does not imply upstream API equivalence. RDKit, Open Babel and PDBFixer/OpenMM were exercised on Windows; GPU and other platforms were not tested.') + '</p>')
    labels = {'partial': ('Частично', 'Partial'), 'missing': ('Нет', 'Missing')}
    for lib in data['libraries']:
        out += ['<h3 id="lib-' + lib['id'] + '">' + esc(lib['name']) + '</h3>',
                '<p><a href="' + esc(lib['source'], quote=True) + '">' + ('Официальный источник' if ru else 'Primary source') + '</a>. ' + esc(lib['platform'][lang]) + '</p>',
                '<table><thead><tr><th>' + ('Возможности' if ru else 'Capabilities') + '</th><th>' + ('Статус в comp-chem / код' if ru else 'comp-chem status / code') + '</th></tr></thead><tbody>']
        if lib.get('platform_source'):
            out.insert(len(out)-1, '<p><a href="' + esc(lib['platform_source'], quote=True) + '">' + ('Источник по платформам' if ru else 'Platform source') + '</a></p>')
        for feature in lib['features']:
            paths = ', '.join('<code>' + esc(p) + '</code>' for p in feature['paths'])
            out.append('<tr><td>' + esc(feature.get('name_ru', feature['name']) if ru else feature['name']) + '</td><td>' + labels[feature['status']][0 if ru else 1] + (': ' + paths if paths else '') + '</td></tr>')
        out += ['</tbody></table>', '<p>' + ('Добавить / проверить: ' if ru else 'Next work / validation: ') + esc(lib['next'][lang]) + '</p>']
    out.append(END)
    return '\n'.join(out)


def main():
    data = json.loads((ROOT / 'docs/library-registry.json').read_text(encoding='utf-8'))
    assert len(data['libraries']) == 32
    assert len({x['id'] for x in data['libraries']}) == 32
    for lib in data['libraries']:
        for feature in lib['features']:
            assert feature['status'] in ('partial', 'missing')
            for path in feature['paths']:
                assert (ROOT / path).is_file(), path
    for lang in ('en', 'ru'):
        path = ROOT / f'docs/{lang}/index.html'
        page = path.read_text(encoding='utf-8')
        block = render(data, lang)
        if START in page:
            page = re.sub(re.escape(START) + r'.*?' + re.escape(END), lambda _: block, page, flags=re.S)
        else:
            page = page.replace('<hr>\n<footer>', block + '\n\n<hr>\n<footer>')
        path.write_text(page, encoding='utf-8')
    print(f"Rendered {len(data['libraries'])} libraries into EN/RU HTML")


if __name__ == '__main__':
    main()
