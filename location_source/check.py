from pathlib import Path
import pymupdf as fitz
from PIL import Image
D=Path(__file__).resolve().parent
doc=fitz.open(D/'Location.pdf')
p=doc[0]
assert len(doc)==1
dims=[round(v*25.4/72,2) for v in (p.rect.width,p.rect.height)]
assert dims==[166,110]
pts=min(s['size'] for b in p.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans'])
assert pts>=8 and not p.get_images()
png=Image.open(D/'Location.png')
assert min(png.info['dpi'])>599
assert all(n in p.get_text() for n in ('Cape Cod','Princess Anne','Farum','Canada','Sweden','Germany','Denmark','USA'))
print('Page size mm',dims,'minimum pt',pts,'raster objects',len(p.get_images()),'PNG pixels',png.size,'PNG dpi',png.info['dpi'])
p.get_pixmap(matrix=fitz.Matrix(2.65,2.65)).save(D/'preview.png')
