"""Offline interactive structure and supplied-spectrum viewer using RDKit/3Dmol/Plotly."""
import csv
import hashlib
import html
import json
import math
from pathlib import Path

UNITS = {'ir': {'cm^-1'}, 'mass': {'m/z'}, 'uvvis': {'nm', 'eV'}}

def _json(value):
    # JSON is embedded in a script, so HTML closing tags must not be executable.
    return json.dumps(value, ensure_ascii=False, allow_nan=False).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')

def load_spectrum(path, *, kind, x_unit, y_unit, label=None):
    if kind not in UNITS or x_unit not in UNITS[kind]:
        raise ValueError('Spectrum type/unit mismatch; use ir:cm^-1, mass:m/z, uvvis:nm or eV')
    if not isinstance(y_unit, str) or not y_unit.strip():
        raise ValueError('An explicit spectrum intensity unit is required')
    path = Path(path)
    if path.stat().st_size > 16 * 1024 * 1024:
        raise ValueError('Spectrum exceeds 16 MiB')
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['x', 'y']:
            raise ValueError('Spectrum CSV header must be x,y')
        pairs = []
        for row in reader:
            if len(pairs) >= 100000:
                raise ValueError('Spectrum exceeds 100000 points')
            x, y = float(row['x']), float(row['y'])
            if not math.isfinite(x) or not math.isfinite(y) or x <= 0:
                raise ValueError('Spectrum coordinates must be finite; x must be positive')
            if kind == 'mass' and y < 0:
                raise ValueError('Mass spectrum intensity cannot be negative')
            pairs.append((x, y))
    if not pairs:
        raise ValueError('Empty spectrum')
    pairs.sort()
    return dict(kind=kind, x_unit=x_unit, y_unit=y_unit, label=label or path.stem,
                x=[p[0] for p in pairs], y=[p[1] for p in pairs],
                source=str(path), source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                method='supplied data; no spectrum prediction or peak assignment')

def _molecule(smiles, file, generate_3d, seed):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    if smiles is not None and file is not None:
        raise ValueError('Supply smiles or file, not both')
    if smiles is None and file is None:
        return None, None, 'absent'
    if file is not None:
        path = Path(file)
        if path.stat().st_size > 16 * 1024 * 1024:
            raise ValueError('Molecule exceeds 16 MiB')
        if path.suffix.lower() == '.mol':
            mol = Chem.MolFromMolFile(str(path), removeHs=False)
        else:
            from benchmarks.preparation import read_molecule
            mol = read_molecule(path)
    else:
        mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError('Invalid or empty molecule')
    if mol.GetNumAtoms() > 512:
        raise ValueError('Viewer limit: 512 atoms')
    supplied = mol.GetNumConformers() and mol.GetConformer().Is3D()
    model = Chem.Mol(mol) if supplied else None
    state = 'supplied' if supplied else 'absent; request generate_3d explicitly'
    if model is None and generate_3d:
        if not (0 <= seed <= 2147483647):
            raise ValueError('Seed must be 0..2147483647')
        model = Chem.AddHs(Chem.Mol(mol))
        params = AllChem.ETKDGv3(); params.randomSeed = seed
        if AllChem.EmbedMolecule(model, params) != 0:
            raise ValueError('RDKit ETKDGv3 embedding failed')
        if AllChem.MMFFHasAllMoleculeParams(model):
            status = AllChem.MMFFOptimizeMolecule(model, maxIters=1000)
            force_field = 'MMFF94'
        elif AllChem.UFFHasAllMoleculeParams(model):
            status = AllChem.UFFOptimizeMolecule(model, maxIters=1000)
            force_field = 'UFF'
        else:
            raise ValueError('No complete MMFF/UFF parameter coverage for generated geometry')
        if status != 0:
            raise ValueError('RDKit force-field minimization did not converge')
        state = f'generated RDKit ETKDGv3/{force_field}; seed={seed}; not experimental coordinates'
    if model is not None:
        conf = model.GetConformer()
        for point in conf.GetPositions():
            if not all(math.isfinite(float(v)) for v in point):
                raise ValueError('Nonfinite molecular coordinates')
    return mol, model, state

def render(output, *, smiles=None, file=None, spectra=(), generate_3d=False, seed=42, title='Molecular structure and spectra', language='ru', electronic_file=None, photophysics_file=None):
    if language not in ['ru','en']:
        raise ValueError('Interface language must be ru or en')
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D
    mol, model, state = _molecule(smiles, file, generate_3d, seed)
    if mol is None and not spectra and not electronic_file and not photophysics_file:
        raise ValueError('Supply a molecule or at least one spectrum')
    output = Path(output)
    for input_file in [electronic_file,photophysics_file]:
        if input_file and output.resolve()==Path(input_file).resolve():raise ValueError("Viewer cannot overwrite scientific input")
    if file is not None and output.resolve() == Path(file).resolve():
        raise ValueError('Viewer output cannot overwrite the input molecule')
    for spec in spectra:
        if spec.get('source') and output.resolve() == Path(spec['source']).resolve():
            raise ValueError('Viewer output cannot overwrite an input spectrum')
    sections = []
    if mol is not None:
        depiction = Chem.Mol(mol); rdDepictor.Compute2DCoords(depiction)
        draw = rdMolDraw2D.MolDraw2DSVG(600, 400)
        draw.drawOptions().addAtomIndices = True
        draw.DrawMolecule(depiction); draw.FinishDrawing()
        svg = draw.GetDrawingText(); svg = svg[svg.index('<svg'):]
        sections.append('<section><h2>2D structure</h2><p>Wheel to zoom; drag to pan; atom indices match the input.</p><div id="depiction">' + svg + '</div><button id="reset2d">Reset 2D</button></section>')
    assets = []
    scripts = []
    if model is not None or electronic_file:
        root = Path(__file__).with_name('assets')
        manifest = json.loads((root / 'sources.json').read_text(encoding='utf-8'))
        source = root / '3Dmol-2.5.5.min.js'
        data = source.read_bytes()
        if hashlib.sha256(data).hexdigest() != manifest['files'][source.name]:
            raise ValueError('3Dmol.js asset hash mismatch')
        assets.append(data.decode('utf-8').replace('</script', '<\\/script'))
    if model is not None:
        sections.append('<section><h2>3D structure</h2><p>' + html.escape(state) + '</p><div id="molecule3d"></div><label>Style <select id="style3d"><option value="stick">stick</option><option value="sphere">sphere</option><option value="line">line</option></select></label> <button id="reset3d">Reset 3D</button><p id="atom-info">Click an atom for its index and element.</p></section>')
        scripts.append('const viewer=$3Dmol.createViewer("molecule3d",{backgroundColor:"white"});viewer.addModel(' + _json(Chem.MolToMolBlock(model)) + ',"sdf");viewer.setStyle({},{stick:{}});viewer.setClickable({},true,function(atom){document.getElementById("atom-info").textContent=(document.documentElement.lang==="ru"?"Атом ":"Atom ")+atom.index+": "+atom.elem;});viewer.zoomTo();viewer.render();document.getElementById("style3d").onchange=function(){let s={};s[this.value]={};viewer.setStyle({},s);viewer.render();};document.getElementById("reset3d").onclick=()=>{viewer.zoomTo();viewer.render();};window.addEventListener("resize",()=>{viewer.resize();viewer.render();});')
    elif mol is not None:
        sections.append('<section><h2>3D structure</h2><p>No supplied 3D geometry. Explicit generation is available with --generate-3d.</p></section>')
    spectrum_manifest = []
    from .electronic_viewer import panels
    extra_sections,extra_scripts,electronic_meta,has_diagram=panels(electronic_file,photophysics_file)
    sections.extend(extra_sections)
    if spectra or has_diagram:
        import plotly.graph_objects as go
        from plotly.offline import get_plotlyjs
        assets.append(get_plotlyjs().replace('</script', '<\\/script'))
        for i, spec in enumerate(spectra):
            if spec['kind'] not in UNITS or spec['x_unit'] not in UNITS[spec['kind']]:
                raise ValueError('Unsupported spectrum units')
            x, y = spec['x'], spec['y']
            if len(x) != len(y) or not x or len(x) > 100000 or not all(math.isfinite(v) for v in [*x, *y]) or any(v <= 0 for v in x) or (spec['kind'] == 'mass' and any(v < 0 for v in y)) or not spec.get('y_unit', '').strip():
                raise ValueError('Invalid spectrum arrays')
            if spec['kind'] == 'mass':
                sx, sy = [], []
                for a, b in zip(x, y): sx.extend([a, a, None]); sy.extend([0, b, None])
                trace = go.Scatter(x=sx, y=sy, mode='lines', name='mass peaks')
            else:
                trace = go.Scatter(x=x, y=y, mode='lines', name=spec['kind'])
            fig = go.Figure(trace)
            fig.update_layout(xaxis_title=spec['x_unit'], yaxis_title=spec['y_unit'], template='plotly_white', margin=dict(l=70,r=20,t=20,b=60))
            if spec['kind'] == 'ir': fig.update_xaxes(autorange='reversed')
            label = spec.get('label', spec['kind'])
            sections.append(f'<section><h2>{html.escape(label)}</h2><p>Supplied {html.escape(spec["kind"])} data; no spectrum prediction.</p><div id="spectrum-{i}" class="spectrum"></div></section>')
            figure = json.loads(fig.to_json())
            scripts.append(f'Plotly.newPlot("spectrum-{i}",' + _json(figure['data']) + ',' + _json(figure['layout']) + ',{responsive:true,scrollZoom:true,displaylogo:false});')
            spectrum_manifest.append({k: v for k, v in spec.items() if k not in ['x', 'y']})
    scripts.append('const svg=document.querySelector("#depiction svg");if(svg){let scale=1,x=0,y=0,last=null;const draw=()=>{svg.style.transform=`translate(${x}px,${y}px) scale(${scale})`;};const pane=document.getElementById("depiction");pane.addEventListener("wheel",e=>{e.preventDefault();scale=Math.min(8,Math.max(.25,scale*(e.deltaY<0?1.1:.9)));draw();},{passive:false});pane.onpointerdown=e=>{last=[e.clientX,e.clientY];pane.setPointerCapture(e.pointerId);};pane.onpointermove=e=>{if(last){x+=e.clientX-last[0];y+=e.clientY-last[1];last=[e.clientX,e.clientY];draw();}};pane.onpointerup=()=>last=null;pane.onpointercancel=()=>last=null;document.getElementById("reset2d").onclick=()=>{scale=1;x=y=0;draw();};}')
    scripts.extend(extra_scripts)
    provenance = dict(schema='comp-chem.viewer.v1', rdkit_version=rdBase.rdkitVersion, geometry=state, interface_language=language,
                      input_sha256=hashlib.sha256(Path(file).read_bytes() if file is not None else (smiles or '').encode()).hexdigest(),
                      spectra=spectrum_manifest, external_network_required=False, generated_3d=bool(generate_3d and model is not None and state.startswith('generated')))
    provenance.update(electronic_meta)
    page = '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><link rel="icon" href="data:,"><title>' + html.escape(title) + '</title><style>body{font:16px system-ui;margin:24px;background:#f4f6f8;color:#192635}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,480px),1fr));gap:18px}section{background:white;border-radius:12px;padding:20px;min-width:0}h1{font-size:26px}h2{font-size:20px}button,select{font:inherit;padding:6px}#molecule3d{height:400px;position:relative}#depiction{height:400px;overflow:hidden;touch-action:none}#depiction svg{width:100%;height:100%}.spectrum{height:420px}pre{white-space:pre-wrap}</style><h1>' + html.escape(title) + '</h1><main>' + ''.join(sections) + '</main><details><summary>Provenance</summary><pre>' + html.escape(json.dumps(provenance, indent=2)) + '</pre></details>'
    page += ''.join('<script>' + asset + '</script>' for asset in assets)
    page += '<script>' + '\n'.join(scripts) + '</script></html>'
    # UI text is translated independently of molecule labels and scientific data.
    translations = {
        '2D structure': ['2D-структура', '2D structure'],
        '3D structure': ['3D-структура', '3D structure'],
        'Wheel to zoom; drag to pan; atom indices match the input.': ['Колесо — масштаб, перетаскивание — перемещение. Индексы атомов соответствуют входной структуре.', 'Wheel to zoom; drag to pan; atom indices match the input.'],
        'Reset 2D': ['Сбросить 2D', 'Reset 2D'],
        'Reset 3D': ['Сбросить 3D', 'Reset 3D'],
        'Click an atom for its index and element.': ['Нажмите на атом, чтобы увидеть его индекс и элемент.', 'Click an atom for its index and element.'],
        'No supplied 3D geometry. Explicit generation is available with --generate-3d.': ['Исходная 3D-геометрия отсутствует. Для явной генерации используйте --generate-3d.', 'No supplied 3D geometry. Explicit generation is available with --generate-3d.'],
        'Provenance': ['Источники и параметры', 'Provenance'],
        'Molecular structure and spectra': ['Структура молекулы и спектры', 'Molecular structure and spectra'],
        'Style': ['Стиль', 'Style'],
    }
    for key in ['ir','mass','uvvis']:
        translations[f'Supplied {key} data; no spectrum prediction.'] = ['Предоставленные спектральные данные; спектр не предсказывается.', f'Supplied {key} data; no spectrum prediction.']
    index=0
    for original, variants in translations.items():
        if original=='Style':page=page.replace('<label>Style ',f'<label><span data-i18n="t{index}">Style</span> ')
        for tag in ['h1','h2','p','summary']:
            page=page.replace(f'<{tag}>'+original+f'</{tag}>', f'<{tag} data-i18n="t{index}">'+original+f'</{tag}>')
        for tag_id in ['reset2d','reset3d','atom-info']:
            page=page.replace(f'id="{tag_id}">'+original+'<',f'id="{tag_id}" data-i18n="t{index}">'+original+'<')
        index+=1
    controls='<nav aria-label="Interface language"><label id="language-label" for="ui-language">Язык / Language</label> <select id="ui-language"><option value="ru">Русский</option><option value="en">English</option></select></nav>'
    page=page.replace('<main>',controls+'<main>',1)
    localize='const translations='+_json({'t'+str(i):v for i,v in enumerate(translations.values())})+';const plotLabels='+_json({'Download plot as a PNG':'Скачать PNG','Zoom':'Масштаб','Pan':'Перемещение','Zoom in':'Приблизить','Zoom out':'Отдалить','Autoscale':'Автомасштаб','Reset axes':'Сбросить оси'})+';const languageSelect=document.getElementById("ui-language");function setLanguage(lang){document.documentElement.lang=lang;document.querySelectorAll("[data-i18n]").forEach(el=>{el.textContent=translations[el.dataset.i18n][lang==="ru"?0:1];});document.querySelectorAll(".modebar-btn").forEach(el=>{const key=el.dataset.originalLabel||(el.getAttribute("data-title")||el.getAttribute("aria-label"));if(!key)return;el.dataset.originalLabel=key;const label=lang==="ru"?(plotLabels[key]||key):key;el.setAttribute("data-title",label);el.setAttribute("aria-label",label);});const style=document.querySelector("#style3d");if(style){const ru=["Стержни","Сферы","Линии"],en=["Sticks","Spheres","Lines"];Array.from(style.options).forEach((o,i)=>o.textContent=(lang==="ru"?ru:en)[i]);}document.title=document.querySelector("h1").textContent;}languageSelect.value='+_json(language)+';setLanguage(languageSelect.value);languageSelect.onchange=()=>setLanguage(languageSelect.value);'
    page=page.replace('</html>','<script>'+localize+'</script></html>')
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(page, encoding='utf-8')
    provenance['output_sha256'] = hashlib.sha256(output.read_bytes()).hexdigest()
    return provenance
