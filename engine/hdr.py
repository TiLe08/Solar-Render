"""Optional AV1 / BT.2020 PQ export. Requires ffmpeg with libsvtav1."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from engine.astro.kernels import MAT_BT709_TO_BT2020, pq_encode


def encode(frames, output, fps=24, white_nits=203.):
    """Stream linear RGB frames to an atomic 10-bit PQ export without saving a frame stack."""
    path = Path(output)
    if path.exists():
        raise ValueError('Choose a new output file')
    if not (1 <= fps <= 120 and 0 < white_nits <= 1000):
        raise ValueError('Use 1 to 120 fps and white within 1000 nits')
    seq = iter(frames)
    first = next(seq, None)
    if first is None:
        raise ValueError('Empty sequence')
    h,w,c = first.shape
    if w%2 or h%2 or c!=3 or min(w,h)<64:
        raise ValueError('Use even RGB dimensions of at least 64')
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        dest=Path(temp)/'video.mp4'
        cmd=['ffmpeg','-nostdin','-v','error','-f','rawvideo','-pix_fmt','rgb48le',
             '-video_size',f'{w}x{h}','-framerate',str(fps),'-i','pipe:0','-an',
             '-vf','scale=out_color_matrix=bt2020:out_range=tv,format=yuv420p10le',
             '-color_primaries','bt2020','-color_trc','smpte2084','-colorspace','bt2020nc',
             '-color_range','tv','-c:v','libsvtav1','-preset','10','-crf','19',
             '-svtav1-params','lp=2',
             '-bsf:v','av1_metadata=color_primaries=9:transfer_characteristics=16:matrix_coefficients=9:color_range=tv',
             '-movflags','+faststart',str(dest)]
        import itertools
        with subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL) as process:
            for a in itertools.chain([first],seq):
                if a.shape!=first.shape or not np.isfinite(a).all():
                    raise ValueError('Check frame shape and finite values')
                nits = np.maximum(0, a @ MAT_BT709_TO_BT2020.T)*white_nits
                peak = nits.max(-1, keepdims=True)
                # A continuous knee above diffuse white, asymptotic to 1000 nits.
                cap = 300+700*(-np.expm1(-np.maximum(0,peak-300)/700))
                pq = pq_encode(nits*np.minimum(1,cap/np.maximum(peak,1)))
                process.stdin.write(np.rint(pq*65535).astype('<u2').tobytes())
        if process.returncode:
            raise RuntimeError('ffmpeg AV1 export failed. Check libsvtav1 support.')
        dest.rename(path)


def orbit(name, width, count):
    from engine import dust
    # Compute light transport once. Only the camera projection changes between frames.
    state=dust.solve(name, 64, 4)
    for angle in np.linspace(-29, 29, count):
        yield dust.render(state, name, width, width*9//16, angle)*.64


if __name__ == '__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('volume',choices=['rift','shell'])
    cli.add_argument('--width',type=int,default=640)
    cli.add_argument('--frames',type=int,default=72)
    cli.add_argument('--out',type=Path,required=True)
    args=cli.parse_args()
    if args.width%32 or not 128<=args.width<=4096 or args.frames<2:
        cli.error('Choose a width in steps of 32 from 128 to 4096 and at least two frames')
    encode(orbit(args.volume,args.width,args.frames),args.out)
    print(args.out,'| synthetic dust orbit | AV1, BT.2020 PQ, 24 fps')
