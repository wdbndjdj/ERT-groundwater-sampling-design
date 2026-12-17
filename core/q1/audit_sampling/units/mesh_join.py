"""Independent grid joins and raw spreadsheet spot checks; no measurements written."""
import sys
sys.dont_write_bytecode=True
from verify import configure,recheck,emit,pinned,sha,pin,read,load,check,np,math,ZipFile,json
from xml.etree import ElementTree as xml
from io import BytesIO
def fill(a,b,ratio,spacing):
    size=0.;out=[]
    while size<b:
        spacing*=ratio;size+=spacing;out.append(a+size)
    return np.array(out)
def pad(t,r,p,top=True):
    left=-fill(-t[0],p,r,t[1]-t[0])[::-1] if top else []
    return np.r_[left,t,fill(t[-1],p,r,t[-1]-t[-2])]
def cuts(pins,h):
    return np.r_[np.concatenate([np.linspace(a,b,1+math.ceil((b-a)/h))[:-1] for a,b in zip(pins,pins[1:])]),pins[-1]]
def checkmesh(axes,faces,xyz,shape):
    check(list(len(x)-1 for x in axes)==shape,"Mesh shape")
    error=0.
    for a,b,c in zip(axes,faces,xyz.T):
        error=max(error,float(abs(a[:,None]-np.r_[b,c][None,:]).min(0).max()))
    check(error<1e-10,"Missing contact or block boundary")
    return {"cells":shape,"max_contact_or_block_offset_m":error}
def field():
    d=read(MD/"identifiability/basis.csv")
    check(len(d)==257 and d[-1]["region"]=="exterior","Maryland exterior")
    cfg=json.loads(pin(MD/"configs/study.json").read_bytes())
    target=np.array(np.meshgrid(*(np.convolve(cfg["block_"+t],[.5,.5],"valid") for t in "xyz"),indexing="ij")).reshape(3,-1).T
    points=np.array([[float(r[t+"_m"]) for t in "xyz"] for r in d[:-1]])
    check(np.allclose(points,target,atol=1e-12,rtol=0),"Nominal block centres")
    cfg=json.loads(pin(MD/"configs/specificity.json").read_bytes())
    mode=np.exp(-.5*(((target-cfg["center"])/cfg["width"])**2).sum(1))
    check(np.max(abs(mode/mode.max()-[float(r["screen_gaussian"]) for r in d[:-1]]))<1e-12,"Maryland template")
    output={"maryland":{"source_center_depth_m":cfg["center"][2],"third_block_centre_m":float(points[2,2]),"nominal_blocks":len(points)}}
    xyz=load(Q/"cape/operators/primary.npz")["xyz"]
    faces=(np.arange(-1.,16.,2.),np.arange(-1.,12.,2.),np.arange(6.,31.,4.))
    nodes=[pad(np.arange(a,b+1.),1.6,45.,j!=2) for j,(a,b) in enumerate([(-1.,15.),(-1.,11.),(0.,32.)])]
    config=json.loads(pin(Q/"cape/operators/primary.json").read_bytes())
    output["cape"]=checkmesh(nodes,faces,xyz,config["shape"])
    xyz=load(Q/"farum_test/operators/primary.npz")["xyz"]
    faces=(np.arange(-6.,10.),np.arange(-8.,6.),np.arange(10.,22.))
    core=[cuts(np.unique(np.round(np.r_[f,x],7)),.5) for f,x in zip(faces,xyz.T)]
    nodes=[pad(x,1.75,35.) for x in core[:2]]+[pad(np.r_[0.,2.5,5.,7.,8.5,9.25,9.7,core[2]],1.7,35.,False)]
    config=json.loads(pin(Q/"farum_test/operators/primary.json").read_bytes())
    output["farum"]=checkmesh(nodes,faces,xyz,config["shape"])
    d=LAB/"derived"
    xyz=np.array([[float(r[k]) for k in ["x_m","y_m","depth_m"]] for r in read(d/"electrodes.csv") if r["kind"]=="surface"])
    holes=np.array([[float(r[k]) for k in ["xmin_m","xmax_m","ymin_m","ymax_m"]] for r in read(d/"barriers.csv")])
    dims=[4.2926,2.4384,.36]
    faces=[np.linspace(0.,n,k+1) for n,k in zip(dims,[20,12,4])]
    config=json.loads(pin(LAB/"physics/audit.json").read_bytes())
    for name,h,n in [("primary",.04,12),("refined",.025,20)]:
        xy=[cuts(np.unique(np.round(np.r_[xyz[:,k],faces[k],holes[:,2*k:2*k+2].ravel()],12)),h) for k in [0,1]]
        nodes=xy+[np.linspace(0.,.36,n+1)]
        details=config["solid"][name]
        result=checkmesh(nodes,faces,xyz,details["grid_cells"])
        x,y=np.meshgrid(*[(a[1:]+a[:-1])*.5 for a in xy],indexing="ij")
        active=np.ones(x.shape,bool)
        for a,b,c,d in holes:
            active&=~((x>a)&(x<b)&(y>c)&(y<d))
        area=np.outer(np.diff(xy[0]),np.diff(xy[1]))[active].sum()
        check(int(active.sum())*n==details["active_cells"] and abs(area*.36-details["active_volume_m3"])<1e-12,"Tank excision")
        result.update(active_cells=details["active_cells"],active_volume_m3=details["active_volume_m3"])
        output["tank_"+name]=result
    return output
def workbook():
    archive=pin(LAB/"3D_tank_well_and_electrode_locations.zip")
    check(sha(archive)==json.loads(pin(LAB/"derived/audit.json").read_bytes())["workbook_sha256"],"Tank zip")
    seq=read(LAB/"derived/sequence.csv")
    spot={int(next(r["seq"] for r in seq if r["line"]==line)) for line in "ABD"}
    obs=load(LAB/"derived/observations.npz")
    with ZipFile(archive) as source:
        name,=[s for s in source.namelist() if s.endswith("/Experiment_3_Electrical_Resistivity.xlsx")]
        book=BytesIO(source.read(name))
    found=0;err=0.
    with ZipFile(book) as workbook:
        labels=["".join(e.itertext()) for e in xml.fromstring(workbook.read("xl/sharedStrings.xml"))]
        with workbook.open("xl/worksheets/sheet1.xml") as f:
            for _,element in xml.iterparse(f,events=["end"]):
                if not element.tag.endswith("}row"):continue
                row=int(element.attrib["r"])
                if row==1 or row-1 in spot:
                    cells={c.attrib["r"].rstrip("1234567890"):c.findtext("{*}v") for c in element}
                    if row==1:
                        check([labels[int(cells[k])].strip() for k in ["K","L","AC"]]==["Vp","In","Resistance (ohms)"],"Tank source labels")
                    else:
                        j=row-2
                        v,i,cache=[float(cells[k]) for k in ["K","L","AC"]]
                        check(v==obs["voltage_mv"][0,j] and i==obs["current_ma"][0,j] and i!=0,"Tank V/I cell match")
                        err=max(err,abs((v/i)/cache-1))
                        found+=1
                element.clear()
                if found==len(spot):break
    check(found==3 and err<1.e-10,"Tank cached-cell agreement")
    return {"raw_spots":found,"maximum_relative_cache_discrepancy":err}
if __name__=="__main__":
    Q,MD,LAB=configure()
    obj=field()
    obj["tank_workbook"]=workbook()
    recheck()
    print(json.dumps(obj,indent=2))
    emit("joins.json",{"summary":obj,"source_sha256":pinned})
