"""Check reference anchors and compile/run every standalone Rust example.

Uses only Python's standard library plus Cargo. Generated files stay in target/.
Run: python tools/check_docs.py
"""
from html.parser import HTMLParser
from pathlib import Path
import json
import hashlib
import subprocess

ROOT = Path(__file__).resolve().parents[1]


class Reference(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.ids, self.links, self.blocks = [], [], []
        self.pre = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if 'id' in attrs:
            self.ids.append(attrs['id'])
        if tag == 'a' and attrs.get('href', '').startswith('#'):
            self.links.append(attrs['href'][1:])
        if tag == 'pre':
            self.pre = []

    def handle_endtag(self, tag):
        if tag == 'pre' and self.pre is not None:
            self.blocks.append(''.join(self.pre))
            self.pre = None

    def handle_data(self, data):
        if self.pre is not None:
            self.pre.append(data)


def main():
    sources=ROOT/'reference/rdkit/sources.json'
    if sources.is_file():
        for record in json.loads(sources.read_text(encoding='utf-8'))['files']:
            path=sources.parent/record['file']
            assert hashlib.sha256(path.read_bytes()).hexdigest()==record['sha256'], f'Reference hash mismatch: {path}'
    parsers = {}
    for lang in ('en', 'ru'):
        parser = Reference()
        parser.feed((ROOT / f'docs/{lang}/index.html').read_text(encoding='utf-8'))
        assert len(parser.ids) == len(set(parser.ids)), f'{lang}: duplicate IDs'
        assert not (set(parser.links) - set(parser.ids)), f'{lang}: broken anchors'
        parsers[lang] = parser
    assert set(parsers['en'].ids) == set(parsers['ru'].ids), 'EN/RU anchor mismatch'
    registry = json.loads((ROOT / 'docs/library-registry.json').read_text(encoding='utf-8'))
    assert len(registry['libraries']) == 32
    for lib in registry['libraries']:
        for feature in lib['features']:
            for path in feature['paths']:
                assert (ROOT / path).is_file(), path
    work = ROOT / 'target/doc-examples'
    (work / 'src/bin').mkdir(parents=True, exist_ok=True)
    manifest = '[package]\nname = "doc-examples"\nversion = "0.0.0"\nedition = "2021"\n[workspace]\n[dependencies]\n'
    members = ['chem-viz','chem-workflow','core-chem','chem-io','chem-descriptors','chem-scoring','docking','quantum-chem','force-field','chem-conformers']
    for name in members:
        manifest += name + ' = { path = "' + (ROOT / 'crates' / name).as_posix() + '" }\n'
    manifest += 'rand = "0.10.3"\nnalgebra = "0.35"\n'
    (work / 'Cargo.toml').write_text(manifest, encoding='utf-8')
    count = 0
    for lang, parser in parsers.items():
        for i, block in enumerate(parser.blocks):
            if 'fn main()' not in block:
                continue
            name = f'{lang}_{i:02}'
            (work / f'src/bin/{name}.rs').write_text(block,encoding='utf-8')
            result = subprocess.run(['cargo','run','--offline','--quiet','--manifest-path',str(work / 'Cargo.toml'),'--bin',name],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',errors='replace')
            if result.returncode:
                raise RuntimeError(name+'\n'+result.stdout+'\n'+result.stderr)
            count += 1
    print(f'EN/RU anchors, 32 library entries and {count} standalone Rust examples passed')


if __name__ == '__main__':
    main()
