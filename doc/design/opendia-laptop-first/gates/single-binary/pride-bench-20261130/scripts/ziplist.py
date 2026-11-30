import io, sys, urllib.request, zipfile
class R(io.RawIOBase):
    def __init__(s,u):
        s.u=u; s.p=0
        s.n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length'])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0):
        s.p = o if w==0 else (s.p+o if w==1 else s.n+o); return s.p
    def readinto(s,b):
        if s.p>=s.n: return 0
        e=min(s.p+len(b),s.n)-1
        d=urllib.request.urlopen(urllib.request.Request(s.u,headers={'Range':f'bytes={s.p}-{e}'}),timeout=120).read()
        b[:len(d)]=d; s.p+=len(d); return len(d)
for u in sys.argv[1:]:
    z=zipfile.ZipFile(io.BufferedReader(R(u),buffer_size=1<<20))
    tops={}
    for i in z.infolist():
        t=i.filename.split('/')[0] if '/' in i.filename else i.filename
        k='/'.join(i.filename.split('/')[:2])
        tops[k]=tops.get(k,0)+i.file_size
    print(u.rsplit('/',1)[1]); [print('  ',k,round(v/1e9,2)) for k,v in sorted(tops.items()) if v>1e8]
