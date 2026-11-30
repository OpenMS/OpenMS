"""zipget.py URL REGEX DEST: extract the members under the first-level folders matching REGEX from a remote zip by HTTP
range reads (no full download). Prints the selected folders."""
import io, os, re, shutil, sys, urllib.request, zipfile
class R(io.RawIOBase):
    def __init__(s, u):
        s.u, s.p = u, 0
        s.n = int(urllib.request.urlopen(urllib.request.Request(u, method='HEAD'), timeout=60).headers['Content-Length'])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0):
        s.p = o if w == 0 else (s.p + o if w == 1 else s.n + o); return s.p
    def readinto(s, b):
        if s.p >= s.n: return 0
        e = min(s.p + len(b), s.n) - 1
        for k in range(5):
            try:
                d = urllib.request.urlopen(urllib.request.Request(s.u, headers={'Range': f'bytes={s.p}-{e}'}), timeout=300).read(); break
            except Exception:
                if k == 4: raise
        b[:len(d)] = d; s.p += len(d); return len(d)
u, rx, dest = sys.argv[1:4]
z = zipfile.ZipFile(io.BufferedReader(R(u), buffer_size=64 << 20))
sel = sorted({m.filename.split('/')[1] for m in z.infolist() if m.filename.count('/') >= 2 and re.search(rx, m.filename.split('/')[1])})
print('\n'.join(sel))
for m in z.infolist():
    parts = m.filename.split('/')
    if len(parts) >= 3 and parts[1] in sel and not m.is_dir():
        out = os.path.join(dest, *parts[1:]); os.makedirs(os.path.dirname(out), exist_ok=True)
        with z.open(m) as a, open(out, 'wb') as b: shutil.copyfileobj(a, b, 64 << 20)
