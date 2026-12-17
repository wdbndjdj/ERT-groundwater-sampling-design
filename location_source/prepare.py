"""Download or reuse pinned Natural Earth data, then clip two public-domain regions."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
if (HERE/'vendor').is_dir():sys.path.insert(0,str(HERE/'vendor'))
import shapefile
from shapely.geometry import shape,mapping,box
from shapely.ops import unary_union
import hashlib, json, urllib.request, gzip
FILES={
'admin_0_boundary_lines_land':'16ead035f539c8b6c23650c5845d86ad3556553e7456bdf9b4730210f26aacbe',
'land':'e547d749445eaa0964aba76738090ec88f5e63c4585122170f98c67a7ea922dc',
'lakes':'0803a06f9c3cb4671d89b68c48b142aad9366ba40f665245e12a913fbc61722a',
'rivers_lake_centerlines':'ded71b01870855ccfe19b51f2ec14c9bb48fae23c0e9f3c11974d426433b5c38'}
regions={'US':[-81.5,36.25,-66.7,46.55],'DK':[6.15,53.83,14.06,57.91]}
src=HERE/'source'
src.mkdir(exist_ok=True)
readers={}
for name,digest in FILES.items():
    out=src/(name+'.zip')
    collection='cultural' if name.startswith('admin_') else 'physical'
    url=f'https://naturalearth.s3.amazonaws.com/10m_{collection}/ne_10m_{name}.zip'
    if not out.exists():out.write_bytes(urllib.request.urlopen(url,timeout=60).read())
    if hashlib.sha256(out.read_bytes()).hexdigest()!=digest:raise ValueError('Natural Earth release differs: '+name)
    readers[name]=shapefile.Reader(str(out))
def flatten(geom):
    if geom.is_empty:return
    if hasattr(geom,'geoms'):
        for part in geom.geoms: yield from flatten(part)
    elif geom.geom_type in ['Polygon','LineString']:
        yield geom
output={}
for k,bounds in regions.items():
    extent=box(*bounds)
    data={'bounds':bounds}
    for n,(key,reader) in enumerate(readers.items()):
        layers=[]
        for feature in reader.iterShapeRecords(bbox=bounds):
            if n==3 and feature.record.scalerank>8:continue
            if n==0 and set([feature.record.ADM0_A3_L,feature.record.ADM0_A3_R]) not in [{'USA','CAN'},{'DNK','DEU'}]:continue
            for poly in flatten(shape(feature.shape.__geo_interface__)):
                if not poly.intersects(extent):continue
                for g in flatten(poly.intersection(extent)):
                    if g.geom_type=='Polygon' and g.area<0.0004:continue
                    simp=g.simplify(0.0035,preserve_topology=True)
                    layers.append(mapping(simp))
        data[['border','land','lakes','river'][n]]=layers
        print(k,key,len(layers), flush=True)
    dry=unary_union([shape(g) for g in data['land']]).difference(unary_union([shape(g) for g in data['lakes']]))
    data['border']=[mapping(g) for edge in data['border'] for g in flatten(shape(edge).intersection(dry)) if g.length>.012]
    output[k]=data
(HERE/'coasts.json.gz').write_bytes(gzip.compress(json.dumps(output,separators=(',',':')).encode(),mtime=0))
