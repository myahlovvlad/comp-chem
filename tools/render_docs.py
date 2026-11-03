"""Print both HTML references with an installed Chromium browser.

python tools/render_docs.py [--browser PATH]
Requires Edge/Chrome/Chromium. PDFs remain beside their HTML sources.
"""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--browser')
    args = parser.parse_args()
    candidates = [args.browser, shutil.which('chromium'), shutil.which('chromium-browser'), shutil.which('google-chrome')]
    for env in ('PROGRAMFILES(X86)', 'PROGRAMFILES', 'LOCALAPPDATA'):
        base = Path(os.environ.get(env, '.'))
        candidates += [str(base / 'Microsoft/Edge/Application/msedge.exe'),str(base / 'Google/Chrome/Application/chrome.exe')]
    browser = next((p for p in candidates if p and Path(p).is_file()),None)
    if not browser:
        parser.error('No Chromium browser found; pass --browser PATH')
    for lang in ('en','ru'):
        source = ROOT / f'docs/{lang}/index.html'
        output = source.with_suffix('.pdf')
        with tempfile.TemporaryDirectory(prefix='comp-chem-docs-') as profile:
            result = subprocess.run([browser,'--headless','--disable-gpu','--no-first-run','--no-pdf-header-footer',
                '--user-data-dir='+profile,'--print-to-pdf='+str(output),source.as_uri()],capture_output=True,timeout=60)
            if result.returncode:
                raise RuntimeError(result.stderr.decode(errors='replace'))
        assert output.is_file() and output.stat().st_size > 1000, output
        print(f'{lang}: {output.stat().st_size} bytes')


if __name__ == '__main__':
    main()
