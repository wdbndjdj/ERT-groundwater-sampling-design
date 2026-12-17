"""Read-only audit of the two tables, the vector marks and the printed values."""
from pathlib import Path
from decimal import Decimal
from hashlib import sha256
import sys, csv, json
import pymupdf as pdf

root = Path(__file__).resolve().parent
filename = Path(sys.argv[1]) if len(sys.argv)>1 else root/'clock_comparison.pdf'
def need(ok, message):
    if not ok:
        raise ValueError(message)

def table(name, key):
    with (root/name).open(encoding='utf-8-sig', newline='') as f:
        result=list(csv.DictReader(f, strict=True))
    return {r[key]:r for r in result}

def number(s):
    a, _, b = s.partition("/")
    return Decimal(a)/Decimal(b or "1")

water = table('chronology2.csv','policy')
electrical = table('summary.csv','model')
need(len(water)==23 and len(electrical)==5,'input dimensions')
audit=json.loads((root/'input_summary.json').read_text(encoding='utf8'))
for key,name in [('water','chronology2.csv'),('electrical','summary.csv')]:
    need(sha256((root/name).read_bytes()).hexdigest()==audit[key]['sha256'],name+' hash')
doc = pdf.open(filename)
need(len(doc)==1,'page count')
p=doc[0]
need(not p.get_images(full=True),'unexpected raster content')
fonts=p.get_fonts()
need(len(fonts)==2 and all(f[1]=='ttf' and doc.extract_font(f[0])[3] for f in fonts),'font embedding')
sizes=[s["size"] for b in p.get_text("dict")["blocks"] for l in b["lines"] for s in l["spans"]]
need(min(sizes)>=7.999,'font size')
need(all(abs(a*25.4/72-b)<.01 for a,b in zip([p.rect.width,p.rect.height],[160,77])),'physical size')
s=p.get_text()
need(all(q in s for q in ['15 dates','14 shared dates','(µS cm⁻¹)','Current','Prior','First']),'axis titles')
words=[((w[0]+w[2])/2,(w[1]+w[3])/2,w[4]) for w in p.get_text("words")]
paths=p.get_drawings()
marks=[((d['rect'].x0+d['rect'].x1)/2, (d['rect'].y0+d['rect'].y1)/2, d['items'][0][0])
       for d in paths if d['type']=='fs' and d['rect'].y0>50]
need(len(marks)==27,'total marker count')
counts=[0,0]
empty=[]
for i,(names,x0,arm) in enumerate([
    (["0","6","12","18","24","36","48"],23.2,("latest_day","latest_sample")),
    (["K","Z","ZK","F","Smooth"],251.0,("current","previous","first"))]):
    for j,key in enumerate(names):
        y=51+148*(j+.5)/len(names)
        text=[v for x,yy,v in sorted(words) if abs(yy-y)<2 and (x<210)==(i==0)]
        need(text[0]==key and len(text)==1+len(arm),'unknown row: '+key)
        for k,col in enumerate(arm):
            if i==0:
                row=water.get(col+'_lag'+key)
                if row is None:
                    need(text[k+1]=='–','expected dash')
                    empty.append((key,col))
                    continue
                need(row['scores']=='15','unexpected water date count')
                value=number(row['mean_shortfall_exact'])
            else:
                need(electrical[key]['n_dates']=='14','unexpected electrical date count')
                value=number(electrical[key][col])
            need(text[k+1]==format(value,'.2f'),f'unexpected printed value: {key} / {col}')
            x=x0+95*float(value)/250
            shape=('c','re','l')[k]
            found=[m for m in marks if abs(m[0]-x)<.002 and abs(m[1]-y)<8 and m[2]==shape]
            need(len(found)==1,f'unexpected vector marker: {key} / {col}')
            marks.remove(found[0])
            counts[i]+=1
need(not marks and counts==[12,15],'unmatched points')
need(empty==[('18','latest_sample'),('36','latest_sample')],'unexpected missing values')
print('PASS: 27/27 vector locations, marker shapes and printed values agree with the aggregate CSVs.')
print('PASS: 18 h and 36 h single-profile cells are dashes with no markers.')
print('PASS: 1 page; 160 x 77 mm; minimum 8 pt; 2 embedded TrueType subsets; no raster images.')
print('PDF SHA-256:',sha256(filename.read_bytes()).hexdigest())
