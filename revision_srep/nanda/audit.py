"""Read the deposits as data. No third-party code is executed."""
import base64, csv, hashlib, io, json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.optimize import curve_fit

here = Path(__file__).resolve().parent
folder = here.parents[1]/'tmp/lit/nanda'
folder.mkdir(exist_ok=True,parents=True)
manifest=json.loads((here/'sources.json').read_text())
concs=np.array([0.,30,60,125,250,500,1000,2000])
visible=np.array([1,3,4,5,6,7])
oc=np.array([0,31.25,62.5,125,250,300,400,500,1000,2000])

def files():
    for name,spec in manifest['files'].items():
        path=folder/name
        if not path.exists():
            import requests
            src=f"https://raw.githubusercontent.com/{manifest['repo']}/{manifest['ref']}/{spec['path']}"
            r=requests.get(src,timeout=45)
            r.raise_for_status()
            path.write_bytes(r.content)
        data=path.read_bytes()
        assert hashlib.sha1(b'blob %d\0'%len(data)+data).hexdigest()==spec['blob'],name

def output(name,rows):
    with (here/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def notebook(pattern):
    return json.loads(next(folder.glob(pattern)).read_bytes())['cells']

def displayed(cell):
    s=''.join(cell['outputs'][0]['data']['text/plain'])
    return np.fromstring(s.split('[')[1].split(']')[0],sep=',')

def fractions():
    raw=np.load(folder/'arrestors_fraction.npy',allow_pickle=False)
    nb=notebook('*hysteresis*.ipynb')
    tail=np.array([float(v.split(':')[-1]) for v in nb[6]['outputs'][0]['text']])
    assert len(tail)==23 and np.array_equal(tail,raw[-23:])
    # Layout inferred from the saved output. No mapping CSV was deposited.
    y=1-raw.reshape(3,8,2,3).mean(axis=-1)
    raster=base64.b64decode(''.join(nb[11]['outputs'][0]['data']['image/png']))
    im=np.asarray(Image.open(io.BytesIO(raster)).convert('RGB'))
    ticks=np.flatnonzero(im[:,49:55].mean(axis=(1,2))<120)
    assert len(ticks)==8
    slope,offset=np.polyfit(np.arange(7,-1,-1)/10,ticks,1)
    # Registration against tick marks and saved marker neighbourhoods, no figure export.
    for arm,color in enumerate([2,0]):
        pixels=(im[:,:,color]>205)&(im[:,:,2-color]<20)
        for i,x in zip(visible,[75,205,269,332,396,461]):
            for f in [*y[:,i,arm],y[:,i,arm].mean()]:
                h=round(offset+slope*f)
                if not pixels[h-3:h+4,x-4:x+5].any():
                    # The up triangle at 125 overlaps the red points drawn last.
                    assert i==3 and arm==0 and f==y[2,3,0]
                    assert (im[h-3:h+4,x-4:x+5,2]<20).any()
    return y

def oxygen():
    text=next(folder.glob('*OCR_Final.txt')).read_text(encoding='latin1').splitlines()
    def channel(n):
        i=text.index('oxoplate_channel_trf:540,'+str(n))+1
        while not text[i].strip():i+=1
        keys=text[i].split('\t')[2:]
        data=[]
        for line in text[i+1:]:
            if not line.strip() or line.startswith('oxoplate_'):break
            row=line.split('\t')
            if float(row[1])==0:break
            data.append([float(v) for v in row[2:2+len(keys)]])
        return keys,np.array(data)
    k,d=channel(590)
    names,other=channel(650)
    assert k==names
    ratio=other/d
    z,h=[ratio[:,[k.index(letter+num) for letter in 'BCD']].mean() for num in '23']
    sat=100*((z/ratio)-1)/(z/h-1)
    cols=[k.index(a+str(i)) for a in 'EFG' for i in range(2,12)]
    slopes=np.polyfit(4*np.arange(2,11),2.83*sat[2:11,cols],1)[0]
    od=np.loadtxt(next(folder.glob('od600*.csv')),delimiter=',',encoding='utf-8-sig')
    ocr=-slopes.reshape(3,10)/(od[1:]-od[0,:3].mean())
    nb=notebook('ocr*.ipynb')
    assert np.max(abs(ocr.mean(0)-displayed(nb[7])))<1e-5
    def hill(x,lo,amp,mid,n):return lo+amp/(1+(x/mid)**n)
    fits=[]
    for ids,y in [(np.array([0,1,3,4,5,7,8,9]),ocr.mean(0).round()),(np.arange(10),ocr.mean(0))]:
        pars=curve_fit(hill,oc[ids],y[ids],p0=[0,50,250,3],method='trf')[0]
        fits.append(pars)
    assert np.max(abs(fits[0]-displayed(nb[17])))<.002
    return ocr,fits

def audit():
    files()
    y=fractions()
    ocr,fits=oxygen()
    ref=1-np.load(folder/'chloramphenicol_titration.npy',allow_pickle=False)[:,:,0]
    assert np.max(abs(ref.mean(0)-displayed(notebook('automated*tion.ipynb')[14])))<1e-7
    d=y[:,:,0]-y[:,:,1]
    output('contrasts',[dict(uM=c,visible=int(i in visible),up=y[:,i,0].mean(),down=y[:,i,1].mean(),
            gap=d[:,i].mean(),sd_paired=d[:,i].std(ddof=1),**{'gap'+str(j+1):v for j,v in enumerate(d[:,i])})
            for i,c in enumerate(concs)])
    output('independent',[dict(ocr_uM=x,OCR_mean=ocr[:,i].mean(),fig3D_uM=[0,31,62,125,250,300,400,500,1000,2000][i],
            recovery=ref[:,i].mean()) for i,x in enumerate(oc)])
    print('Notebook subset and all-point OCR Hill parameters',fits)
    return y,fits[1]

if __name__=='__main__':audit()
