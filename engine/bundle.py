"""Read reviewed paths only. Never distribute working folders, caches or private jobs."""
import hashlib
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parents[1]


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def inventory():
    names = (ROOT/'bundle.txt').read_text().splitlines()+['bundle.txt']
    if len(set(names))!=len(names):
        raise ValueError('Duplicate entry in bundle.txt')
    for name in names:
        path=ROOT/name
        if (Path(name).is_absolute() or '..' in Path(name).parts or not path.resolve().is_relative_to(ROOT)
                or path.is_symlink() or not path.is_file()):
            raise ValueError('Missing or unsafe toolkit file '+name)
    return sorted(names)


def sync():
    """List every tracked public file. Review the diff of bundle.txt before committing."""
    import subprocess
    names=subprocess.run(['git','ls-files','-co','--exclude-standard'],cwd=ROOT,capture_output=True,text=True,check=True).stdout.splitlines()
    keep=[n for n in names if (ROOT/n).is_file() and n!='bundle.txt' and not n.startswith('.github/')
          and (not n.startswith('gallery/') or n=='gallery/footprint-results.txt')]
    (ROOT/'bundle.txt').write_text('\n'.join(sorted(keep))+'\n')
    print(len(keep),'files listed in bundle.txt')


def build(dest):
    manifest=[]
    with zipfile.ZipFile(dest,'x') as out:
        def add(name,data):
            info=zipfile.ZipInfo('Solar-Render/'+name)
            info.external_attr=0o100644 << 16
            out.writestr(info,data,zipfile.ZIP_DEFLATED,9)
        for name in inventory():
            data=(ROOT/name).read_bytes()
            if name.endswith('.md'):
                data=data.replace(b'](../gallery/', b'](https://github.com/TiLe08/Solar-Render/blob/main/gallery/')
            manifest.append(hashlib.sha256(data).hexdigest()+'  '+name+'\n')
            add(name,data)
        add('SHA256SUMS',''.join(manifest).encode())
    print(dest, dest.stat().st_size, 'bytes')


if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--sync']:
        sync()
    else:
        build(Path(sys.argv[1] if len(sys.argv)>1 else 'Solar-Render.zip'))
