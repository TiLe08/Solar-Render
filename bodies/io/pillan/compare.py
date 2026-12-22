"""Always use the same angular crop when showing height sensitivity."""
from pathlib import Path
import sys
import json
from PIL import Image, ImageDraw, ImageFont


def compare(out):
    evidence=json.loads(Path('geometry.json').read_text())
    evidence['adopted'].update(nominal_scarp_m=440,range_to_rim_m_approx=2200,exposure=2.75)
    evidence['observations'].append('https://www.researchgate.net/publication/252093057_Extreme_Volcanism_on_Jupiter%27s_Moon_IO')
    evidence['diagnostic']='Projected Planck-equivalent areas at 1300 K seen from the station. These single wavelengths and viewing direction differ from Galileo SSI passbands and viewing geometry.'
    evidence['sensitivity']=[]
    panels=Image.new('RGB',(3*522,427),(18,19,21))
    draw=ImageDraw.Draw(panels)
    for i,(tag,height) in enumerate([('Low',220),('Ground',440),('High',660)]):
        area=list(map(float,Path(f'{height}.area').read_text().split()))
        if not all(0<a<250000 for a in area):
            raise ValueError(f'Check hot pixel coverage at {height} m')
        evidence['sensitivity'].append(dict(nominal_scarp_m=height,area_750nm_m2=area[0],area_1000nm_m2=area[1]))
        frame=Image.open(out/f'Pillan-{tag}.png').resize((1296,756),Image.Resampling.LANCZOS)
        panels.paste(frame.crop((423,71,941,441)),(i*522+2,2))
        draw.text((i*522+20,389),f'{height} m assumed relief',font=ImageFont.load_default(size=22),fill=(234,235,237))
    panels.save(out/'Pillan-Relief.png')
    (out/'Pillan-Ground.json').write_text(json.dumps(evidence,indent=2))


if __name__=='__main__':
    compare(Path(sys.argv[1]))
