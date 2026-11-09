"""Electronic fields and explicit-state diagrams in offline HTML."""
import hashlib
import json
import math
from pathlib import Path

def read_electronic(path):
    from .contracts import validate_response
    path=Path(path)
    if path.stat().st_size>64*1024*1024:raise ValueError('Electronic input exceeds 64 MiB')
    response=json.loads(path.read_text(encoding='utf-8-sig'));validate_response(response)
    if response['operation']!='qm.electronic_structure' or response['status'] not in ['ok','partial']:raise ValueError('Expected successful qm.electronic_structure envelope')
    r=response['result'];shape=r['shape']
    from jsonschema import Draft202012Validator
    schema=Path(__file__).resolve().parents[1]/'schemas/electronic-result-v1.schema.json'
    Draft202012Validator(json.loads(schema.read_text(encoding='utf-8'))).validate(r)
    if len(shape)!=3 or any(type(n)!=int or n<2 for n in shape) or math.prod(shape)>160000:raise ValueError('Invalid grid dimensions')
    if r['ordering']!='z-fastest' or r['density']['unit']!='e/bohr^3' or not r['converged']:raise ValueError('Unsupported units/order or unconverged wavefunction')
    if len(r['origin_bohr'])!=3 or not all(math.isfinite(x) for x in r['origin_bohr']) or not .15<=r['spacing_bohr']<=1:raise ValueError('Invalid grid geometry')
    for field in [r['density'],*r['orbitals']]:
        if len(field['values'])!=math.prod(shape) or not all(math.isfinite(v) for v in field['values']):raise ValueError('Invalid field size/values')
    if any(v<0 for v in r['density']['values']):raise ValueError('Negative density')
    if any(o['unit']!='bohr^-3/2' for o in r['orbitals']):raise ValueError('Unsupported orbital amplitude unit')
    return r,{'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'provenance':response['provenance']}

def cube(r,values):
    lines=['comp-chem SCF field','coordinates bohr; z-fastest',str(len(r['atoms_bohr']))+' '+' '.join(map(str,r['origin_bohr']))]
    for i,n in enumerate(r['shape']):lines.append(str(n)+' '+' '.join(str(r['spacing_bohr'] if i==j else 0) for j in range(3)))
    for a in r['atoms_bohr']:lines.append(f"{a['atomic_number']} 0 "+' '.join(map(str,a['position'])))
    lines.extend(' '.join(f'{v:.10e}' for v in values[i:i+6]) for i in range(0,len(values),6))
    return '\n'.join(lines)+'\n'

def panels(electronic_file=None,photophysics_file=None):
    from .visualization import _json
    from .photophysics import from_electronic,network
    sections=[];scripts=[];metadata={};diagram=None
    if electronic_file:
        r,metadata['electronic']=read_electronic(electronic_file)
        fields=[{'label':'Density / Плотность (e/bohr³)','cube':cube(r,r['density']['values']),'orbital':False}]
        fields.extend({'label':f"MO {o['index']} {o['spin']}: {o['energy_hartree']:.8f} Ha; occ={o['occupation']}",'cube':cube(r,o['values']),'orbital':True} for o in r['orbitals'])
        from rdkit import Chem
        table=Chem.GetPeriodicTable()
        xyz=str(len(r['atoms_bohr']))+'\nSCF geometry\n'+'\n'.join(table.GetElementSymbol(a['atomic_number'])+' '+' '.join(str(p*.529177210903) for p in a['position']) for a in r['atoms_bohr'])+'\n'
        sections.append('<section><h2>Electronic density / Электронная плотность</h2><p>SCF energy: '+f"{r['energy_hartree']:.12f} Ha; integrated electrons: {r['sampled_electron_count']:.6f} / {r['expected_electrons']}"+'</p><p>Finite grid integral is diagnostic; refine spacing/padding for quantitative integration.</p><div id="electronic3d" style="height:420px;position:relative"></div><label>Field / Поле <select id="field-choice"></select></label><br><label>Isovalue / Изозначение <input id="field-iso" type="number" min="0.0001" max="5" step="0.005" value="0.02"></label><label>Opacity / Прозрачность <input id="field-opacity" type="range" min="0.1" max="1" step="0.1" value="0.6"></label><p>Density: e/bohr³; MO: bohr⁻³ᐟ². Blue/red = positive/negative amplitude; orbital phase is arbitrary.</p></section>')
        scripts.append('const fields='+_json(fields)+';const fieldViewer=$3Dmol.createViewer("electronic3d",{backgroundColor:"white"});fieldViewer.addModel('+_json(xyz)+',"xyz");fieldViewer.setStyle({},{stick:{},sphere:{scale:.2}});const fieldChoice=document.getElementById("field-choice");fields.forEach((f,i)=>fieldChoice.add(new Option(f.label,String(i))));function drawField(){const f=fields[Number(fieldChoice.value)],iso=Number(document.getElementById("field-iso").value),opacity=Number(document.getElementById("field-opacity").value);if(!(iso>0&&iso<=5))return;fieldViewer.removeAllShapes();const volume=new $3Dmol.VolumeData(f.cube,"cube");fieldViewer.addIsosurface(volume,{isoval:iso,color:"#2486cf",opacity,smoothness:1});if(f.orbital)fieldViewer.addIsosurface(volume,{isoval:-iso,color:"#df5263",opacity,smoothness:1});fieldViewer.render();}fieldViewer.zoomTo();drawField();["field-choice","field-iso","field-opacity"].forEach(id=>document.getElementById(id).onchange=drawField);window.addEventListener("resize",()=>{fieldViewer.resize();fieldViewer.render();});window.compChemFieldViewer=fieldViewer;')
        diagram=from_electronic(r)
    if photophysics_file:
        p=Path(photophysics_file)
        if p.stat().st_size>1024*1024:raise ValueError('Photophysics input exceeds 1 MiB')
        diagram=network(**json.loads(p.read_text(encoding='utf-8-sig')))
        metadata['photophysics']={'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
    if diagram:
        sections.append('<section><h2>Jablonski / Яблонский</h2><p>Vertical energies / Вертикальные энергии (eV). Click a state or transition for details.</p><div id="jablonski" style="height:460px"></div><pre id="transition-detail"></pre><details><summary>Processes / Процессы</summary><p>'+', '.join(diagram['process_catalog'])+'</p><p>Only supplied/calculated channels are drawn. Emission, IC/ISC rates and relaxed-state energies require explicit data.</p></details><div id="population-controls"></div><div id="populations"></div></section>')
        scripts.append('const photophysics='+_json(diagram)+''';const byId=Object.fromEntries(photophysics.states.map(s=>[s.id,{...s,x:s.multiplicity===1?0:s.multiplicity-1}]));const jt=[];photophysics.states.forEach(s=>{const x=byId[s.id].x;jt.push({x:[x-.3,x+.3],y:[s.energy_ev,s.energy_ev],mode:"lines+text",text:[s.id,""],line:{width:4},name:s.id,customdata:[s,s]});});const arrows=[];photophysics.transitions.forEach(t=>{const a=byId[t.from],b=byId[t.to],x0=a.x+.15,x1=b.x-.15;arrows.push({ax:x0,ay:a.energy_ev,x:x1,y:b.energy_ev,axref:"x",ayref:"y",xref:"x",yref:"y",showarrow:true,arrowhead:3});jt.push({x:[x0,x1],y:[a.energy_ev,b.energy_ev],mode:"lines+markers",line:{dash:t.rate_status==="unavailable"?"dot":"solid"},name:t.process+" "+t.from+"→"+t.to,customdata:[t,t]});});Plotly.newPlot("jablonski",jt,{template:"plotly_white",yaxis:{title:{text:"Energy / Энергия (eV)"},rangemode:"tozero"},xaxis:{tickvals:[0,2],ticktext:["Singlet / Синглет","Triplet / Триплет"]},annotations:arrows,legend:{orientation:"h",x:0,y:-.35},margin:{l:70,r:20,t:20,b:120}},{responsive:true,scrollZoom:true,displaylogo:false});document.getElementById("jablonski").on("plotly_click",e=>document.getElementById("transition-detail").textContent=JSON.stringify(e.points[0].customdata,null,2));const sim=photophysics.simulation;if(sim){const slider=document.createElement("input");slider.type="range";slider.min=0;slider.max=sim.times_s.length-1;slider.value=0;slider.id="population-time";const label=document.createElement("p");document.getElementById("population-controls").append(slider,label);function drawPopulation(){const i=Number(slider.value);label.textContent="t = "+sim.times_s[i]+" s";Plotly.react("populations",[{type:"bar",x:sim.state_ids,y:sim.populations[i]}],{yaxis:{range:[0,1],title:{text:"Population / Населённость"}},height:300,margin:{t:20}},{responsive:true,displaylogo:false});}slider.oninput=drawPopulation;drawPopulation();}else document.getElementById("population-controls").textContent="Population dynamics unavailable: provide a complete closed rate network / Для кинетики нужна полная сеть скоростей.";''')
        metadata['state_diagram']=diagram
    return sections,scripts,metadata,bool(diagram)
