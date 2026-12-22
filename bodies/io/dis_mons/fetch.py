from pathlib import Path
import hashlib, json, urllib.request
for name,source in json.loads(Path('sources.json').read_text()).items():
    p=Path(name)
    if p.exists():
        a=p.read_bytes()
    else:
        print('Downloading',name,flush=True)
        with urllib.request.urlopen(source['url'],timeout=150) as r:
            a=r.read()
    if hashlib.sha256(a).hexdigest()!=source['sha256']:
        raise ValueError(f'Check original archive or local file for {name}. Unexpected SHA256.')
    if not p.exists():
        p.write_bytes(a)
    print('Verified',name)
