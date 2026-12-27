"""Optional C compiler, downloaded as a single file against the local
Ubuntu package index. No system directories are changed."""
from pathlib import Path
import hashlib
import urllib.request
import sys
base=Path(__file__).resolve().parent
look=Path('/var/lib/apt/lists')
for loc in sorted(look.glob('archive.ubuntu.com_ubuntu_dists_resolute_*_binary-amd64_Packages')):
    with loc.open('rb') as f:
        for line in f:
            if line!=b'Package: tcc\n':continue
            item={}
            for row in f:
                if row==b'\n':break
                if row.startswith((b'Filename: ',b'SHA256: ',b'Size: ')):
                    a,b=row.strip().split(b': ',1)
                    item[a]=b.decode('ascii')
            fil=item[b'Filename']
            assert fil.startswith('pool/') and '..' not in fil
            print('tcc package',fil,'size',item[b'Size'],flush=True)
            for host in ('https://archive.ubuntu.com/ubuntu/','http://archive.ubuntu.com/ubuntu/'):
                try:
                    with urllib.request.urlopen(host+fil,timeout=6) as r:
                        dat=r.read(int(item[b'Size'])+1)
                    if len(dat)==int(item[b'Size']) and hashlib.sha256(dat).hexdigest()==item[b'SHA256']:
                        (base/'local_tcc.deb').write_bytes(dat)
                        print('compiler package matched Ubuntu index')
                        sys.exit(0)
                    print('digest mismatch, discarded')
                except Exception as err:print(type(err).__name__,flush=True)
            print('compiler not obtained; alternative backend available')
            sys.exit(0)
print('no tcc package')
