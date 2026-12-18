"""Reassemble the exact PNGs in the current folder and verify each checksum."""
from pathlib import Path
import hashlib
import json
import sys
import tempfile
from shutil import copyfileobj

ROOT=Path(__file__).resolve().parent

def restore(name):
    if Path(name).name != name or name in ('.','..'):
        raise ValueError('Specify a scene name')
    target=Path(name+'.png')
    expected=json.loads((ROOT/(name+'.json')).read_text())['sha256']
    parts=sorted((ROOT/'originals').glob(name+'.png.[0-9][0-9]'))
    if not parts:
        raise FileNotFoundError(name)
    if target.exists():
        if hashlib.sha256(target.read_bytes()).hexdigest() != expected:
            raise FileExistsError(target)
        print('Already verified',target)
        return
    with tempfile.TemporaryFile() as tmp:
        digest=hashlib.sha256()
        for i,p in enumerate(parts):
            if p.name != f'{name}.png.{i:02}':
                raise ValueError('Missing part')
            content=p.read_bytes()
            digest.update(content)
            tmp.write(content)
        if digest.hexdigest()!=expected:
            raise ValueError('PNG checksum mismatch')
        tmp.seek(0)
        with target.open('xb') as f:
            copyfileobj(tmp,f)
    print('Restored', target,expected)

if __name__=='__main__':
    for name in sys.argv[1:] or [p.stem for p in ROOT.glob('*.json')]:
        restore(name)
