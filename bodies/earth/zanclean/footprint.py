"""Project the full falling grid through the fixed pinhole, independently of occlusion."""
from drive import ROOT,args,config
import json
import subprocess

if __name__=='__main__':
    data=' '.join(map(str,args(config(3840,7))))
    p=subprocess.run([str(ROOT/'footprint')],input=data,text=True,capture_output=True)
    print(json.dumps(json.loads(p.stdout),indent=2))
    p.check_returncode()
