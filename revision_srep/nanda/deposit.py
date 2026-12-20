"""Check the Zenodo central directory and the actual Figure 4A array by byte range."""
from audit import files, folder
import zipfile,requests,io
class Remote(io.RawIOBase):
 def __init__(self):
  self.size=6022000894
  self.pos=0
  self.session=requests.Session()
 def seek(self,n,how=0):
  self.pos=[0,self.pos,self.size][how]+n
  return self.pos
 def tell(self):return self.pos
 def read(self,n=-1):
  end=self.size if n==-1 else min(self.size,self.pos+n)
  if end<=self.pos:return b''
  p=folder/('bytes%d_%d'%(self.pos,end))
  if not p.exists():
   r=self.session.get('https://zenodo.org/records/22019404/files/Bistability_Scripts.zip',headers={'Range':f'bytes={self.pos}-{end-1}','Accept-Encoding':'identity'},stream=True,timeout=30)
   assert r.status_code==206 and r.headers['Content-Range']==f'bytes {self.pos}-{end-1}/{self.size}',(r.status_code,r.headers.get('Content-Range'))
   p.write_bytes(r.content)
  self.pos=end
  return p.read_bytes()

if __name__=='__main__':
    files()
    with zipfile.ZipFile(Remote()) as z:
        assert len(z.infolist())==3955
        assert not any(s.lower().endswith('arrestors_data.csv') for s in z.namelist())
        members=[s for s in z.namelist() if 'Figure4A' in s and not s.endswith('/')]
        print(*members,sep='\n')
        arr,=[s for s in members if s.endswith('arrestors_fraction.npy')]
        assert z.read(arr)==(folder/'arrestors_fraction.npy').read_bytes()
        print('Same 144-value file. No mapping CSV found.')
