"""NIST WebBook table extraction with original units, conditions and references."""
import re,hashlib,json,urllib.request
from pathlib import Path
from html.parser import HTMLParser
from datetime import datetime,timezone
from benchmarks.properties import value
class Tables(HTMLParser):
    def __init__(self):super().__init__(convert_charrefs=True);self.tables=[];self.table=None;self.row=None;self.cell=None;self.heading=[];self.in_heading=False;self.title=''
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if tag in ['h1','h2','h3']:self.in_heading=True;self.heading=[]
        if tag=='table':self.table=dict(heading=self.title,attributes=attrs,rows=[])
        if self.table is not None and tag=='tr':self.row=[]
        if self.row is not None and tag in ['td','th']:self.cell=[]
    def handle_data(self,text):
        if self.in_heading:self.heading.append(text)
        if self.cell is not None:self.cell.append(text)
    def handle_endtag(self,tag):
        if tag in ['h1','h2','h3'] and self.in_heading:self.title=' '.join(''.join(self.heading).split());self.in_heading=False
        if tag in ['td','th'] and self.cell is not None:self.row.append(' '.join(''.join(self.cell).split()));self.cell=None
        if tag=='tr' and self.row is not None:
            if self.row and self.table is not None:self.table['rows'].append(self.row)
            self.row=None
        if tag=='table' and self.table is not None:
            if self.table['rows']:self.tables.append(self.table)
            self.table=None

def query(cas,cache='target/property-cache'):
    if not re.fullmatch(r'\d{2,7}-\d{2}-\d',cas):raise ValueError('NIST provider requires an explicit CAS number')
    digits=cas.replace('-','')
    if sum((i+1)*int(d) for i,d in enumerate(reversed(digits[:-1])))%10!=int(digits[-1]):raise ValueError('CAS checksum mismatch')
    url=f'https://webbook.nist.gov/cgi/cbook.cgi?ID=C{digits}&Units=SI&Mask=7';root=Path(cache);root.mkdir(parents=True,exist_ok=True);key=hashlib.sha256(url.encode()).hexdigest();html=root/(key+'.html');meta=root/(key+'.nist.json')
    if not html.is_file():
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'comp-chem/thermochemistry-source-1.0'}),timeout=45) as response:data=response.read()
        html.write_bytes(data);meta.write_text(json.dumps(dict(url=url,retrieved_utc=datetime.now(timezone.utc).isoformat(),sha256=hashlib.sha256(data).hexdigest())))
    source=json.loads(meta.read_text(encoding='utf-8-sig'));parser=Tables();parser.feed(html.read_text(encoding='utf-8',errors='replace'))
    tables=[t for t in parser.tables if t['attributes'].get('class')=='data' or any('Units' in row or 'Quantity' in row for row in t['rows'])]
    if not tables:raise ValueError('NIST returned no supported thermochemical data tables for this CAS')
    return dict(provider='NIST Chemistry WebBook',identity=dict(cas=cas),source=source,properties=dict(thermochemistry_tables=value(tables,'per table cell','NIST original table extraction; heterogeneous quantities/states, no unsourced averaging',source)),limitations=['Tables retain original quantity, units, method and reference text. Temperature/phase must be read from headings/rows.','Does not compute absent thermochemistry or infer reaction activation barriers.'])
