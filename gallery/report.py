from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import ImageReader
from PIL import Image
from pathlib import Path
import math,sys,json
from io import BytesIO
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from bodies.earth.zanclean.survey import rim,matrix,profile
import numpy as np
E=json.loads((ROOT/'Noto.json').read_text())
D=json.loads((ROOT/'Bellvale-dusk.json').read_text())
photo=Image.open('Noto.png').convert('RGB')
for name,font in [('Book','lora/Lora_400Regular'),('Italic','lora/Lora_400Regular_Italic'),('Body','dm-sans/DMSans_400Regular'),('Bold','dm-sans/DMSans_700Bold'),('Mono','dm-mono/DMMono_400Regular')]:
 path=Path('/usr/share/fonts/truetype/artifacts/'+font+'.ttf')
 if not path.exists():
  fallback=dict(Book='Serif',Italic='Serif',Body='Sans',Bold='Sans-Bold',Mono='SansMono')
  path=Path('/usr/share/fonts/truetype/dejavu/DejaVu'+fallback[name]+'.ttf')
 fm.registerFont(TTFont(name,str(path)))
C=canvas.Canvas("Noto-field-notes.pdf",pagesize=(612,792),pageCompression=1)
C.setTitle('The cataract at Noto | Survey controls and flood scenario')
C.setAuthor('Solar Render')
ink='#192e31';brown='#934a2a';gray='#455959';rule='#bbc6bc';paper='#faf9f4'
def text(x,y,s,size=11,font='Body',color=ink):
 C.setFillColor(colors.HexColor(color));C.setFont(font,size);C.drawString(x,792-y,s)
def line(y,x=43,w=526):
 C.setStrokeColor(colors.HexColor(rule));C.setLineWidth(.65);C.line(x,792-y,x+w,792-y)
def par(y,s,x=43,w=526,size=11.4,lead=16.3,font='Body',color=ink):
 cur=''
 for word in s.split():
  t=(cur+' '+word).strip()
  if fm.stringWidth(t,font,size)>w:
   text(x,y,cur,size,font,color);y+=lead;cur=word
  else:cur=t
 if cur:text(x,y,cur,size,font,color)
 return y+lead
def section(y,s,desc,x=43,w=526):
 text(x,y,s,14.4,'Bold',brown)
 return par(y+20,desc,x,w)+15
def page(n,unit,title):
 C.setFillColor(colors.HexColor(paper));C.rect(0,0,612,792,fill=1,stroke=0)
 text(43,35,'SOLAR RENDER     /     EARTH     +     5.33 Ma',9.4,'Mono',gray);text(410,35,unit,9.3,'Mono',brown)
 line(48);line(746);text(43,764,'NOTO CANYON     /     SE SICILY     /     FIELD NOTES',8.4,'Mono',gray);text(532,764,f'{n:02d} / 06',8.4,'Mono',gray)
 text(42,91,title,29,'Book')
def pic(x,y,w,h,box=None):
 im=photo
 if box:
  im=im.crop(tuple(round(b*photo.width/3840) for b in box))
 r=max(w/im.width,h/im.height)
 iw,ih=w/r,h/r
 im=im.crop(((im.width-iw)/2,(im.height-ih)/2,(im.width+iw)/2,(im.height+ih)/2))
 im.thumbnail((int(w*2.8),int(h*2.8)),Image.Resampling.LANCZOS)
 buf=BytesIO()
 im.save(buf,'JPEG',quality=92,subsampling=0)
 buf.seek(0)
 C.drawImage(ImageReader(buf),x,792-y-h,w,h)
def cap(y,s,x=43,w=526):
 return par(y,s,x,w,9.3,12.7,'Body',gray)
def done(y):
 print('last baseline plus leading',y);C.showPage()
blue='#156276'
def seg(x,y,X,Y,col=gray,width=1):
 C.setStrokeColor(colors.HexColor(col))
 C.setLineWidth(width)
 C.line(x,792-y,X,792-Y)
def dot(x,y,col=blue,r=2):
 C.setFillColor(colors.HexColor(col))
 C.circle(x,792-y,r,fill=1,stroke=0)
def path(pts,col,width):
 for (x,y),(X,Y) in zip(pts,pts[1:]):seg(x,y,X,Y,col,width)
def label(x,y,t,col=gray):
 text(x,y,t,8.6,'Mono',col)

page(1,'01    /    RECONSTRUCTION','The cataract at Noto')
pic(43,111,526,328.75)
cap(457,'North rim of Noto Canyon, looking south-southwest. The upper flow enters from the right and spills toward the observer’s left. Even a clear morning would offer a poor view into the spray at the foot of the falls.')
y=section(514,'Why choose Sicily when the Atlantic entered at Gibraltar?',
 'The two sites record different parts of the proposed flood. Boreholes and seismic profiles trace a roughly 200 km channel across Gibraltar [1]. One model spreads a 2,400 m water-level drop across 370 km of the Alboran region [2]. Such a torrent could have had local drops, but those data do not establish a single high free fall there.')
y=section(y,'The case for an eastern cascade',
 'At Noto, multibeam mapping reveals a limestone amphitheatre about 6 km wide with 700 m of relief and local slopes up to 70°. A buried channel leads toward it. One interpretation puts a retreating waterfall here as water crossed from the western basin toward the Ionian Basin [3–5]. This image tests that interpretation. The exposed cliff, depth of the receiving water and timing remain uncertain [6].')
done(y)

page(2,'02    /    SURVEY','Where the measurements enter')
label(43,122,'A    /    PLAN     •     NORTH UP')
label(315,122,'B    /    CIR-07     •     WSW TO ENE')
def xy(pt):
 e,n=matrix@pt
 return 100+.024*e,245-.024*n
u,v=E['uv_m']
sx,sy=xy([u,v])
def offset(a,d):
 return sx+math.sin(math.radians(a))*d,sy-math.cos(math.radians(a))*d
for a in [170.5,228.5]:
 seg(sx,sy,*offset(a,114),'#a1b6ab',.85)
seg(sx,sy,*offset(199.5,133),'#87a49c',1.25)
pts=list(map(xy,rim))
path(pts,gray,1.3)
for p in pts:dot(*p,gray,1.7)
qs=np.linspace(*E['transverse_limits_m'],80)
crest=list(zip(np.interp(qs,rim[4:,1],rim[4:,0]),qs))
path(list(map(xy,crest)),blue,3.8)
dot(sx,sy,brown,3.4)
label(sx+7,sy-7,'EYE',brown)
label(49,250,'HEAD',blue)
label(177,263,'CANYON')
seg(48,323,96,323,ink,1.5)
label(53,316,'2 km')
label(317,150,'DEPTH IN WATER  /  m')
for val in (500,1000,1500):
 yy=157+val*.084
 seg(346,yy,567,yy,rule,.6)
 label(315,yy+3,str(val))
sec=[(346+(.0204*(x+6000)),157+.084*y) for x,y in profile]
path(sec,blue,1.2)
for x,y in sec:dot(x,y,blue,1.7)
label(343,323,'-6 km')
label(460,323,'0')
label(537,323,'+4 km')
label(434,197,'BREAK',brown)
seg(468,200,468,210,brown,.7)
cap(351,'The grey dots trace 23 positions on the slope map. Blue marks the modeled spill span before local roughness. The three lines show the camera heading and horizontal limits at zero pitch. The section uses 25 seafloor picks and about 4.1× vertical exaggeration. Both plots derive from Figure 4 of [4].')
line(393)
y=section(417,'What the points measure',
 'I read the map graticule, the seismic time axis and the 2.4 km scale bar from the published figure. Longitude and latitude use a local linear conversion of 89.27 and 110.99 km per degree. Each second of two-way time translates to 750 m of water depth at 1,500 m/s. This only converts the water column. It would be inappropriate for an arbitrary rock or sediment layer.')
y=section(y,'What had to be reconstructed',
 'The seismic line crosses the modern seabed. I transferred its shape to the mapped head, scaled the first 430 m of descent to 700 m relief and used distance to the rim for the sidewalls. The upland profile retains 23% of the modern rise, giving a low upstream gradient consistent in scale with the gentle erosion surface in [3]. This factor is a modeling choice. Deposits locally hundreds of metres thick obscure the upstream channel.')
y=section(y,'Location uncertainty',
 'The nominal eye at 36.793° N, 15.295° E uses the modern map registration. Manual picks, an idealized flow direction of 65° and the restored surface imply uncertainty of at least hundreds of metres in plan. The metric details in the code make the model repeatable. They do not locate an ancient outcrop to that precision.')
done(y)

page(3,'03    /    OPTICS','Does it all fit from the ledge?')
f=json.loads((ROOT/'footprint-results.txt').read_text())
pic(43,114,315,196.875)
x0,y0,x1,y1=f['extent_px']
C.setStrokeColor(colors.HexColor('#ffe3af'))
C.setLineWidth(1)
C.rect(43+x0*315/3840,792-114-y1*315/3840,(x1-x0)*315/3840,(y1-y0)*315/3840,stroke=1,fill=0)
label(378,125,'FIXED STATION    /    02',brown)
for i,(k,s) in enumerate([('Eye above rock','1.65 m'),('Above lip datum','%.1f m'%E['eye_relative_to_crest_m']),('Heading','199.5°'),('Pitch','−11.6°'),('Field of view','58° × 38.2°'),('Sun azimuth','106.7°'),('Sun elevation','35.1°')]):
 text(378,151+i*24,k,10.6)
 text(485,151+i*24,s,10.6,'Bold')
cap(330,f"The box bounds {f['inside']:,} of {f['total']:,} tested grid vertices. They lie roughly 1.8 to 5.3 km away by line of sight. The check includes gaps and extends below the nominal pool to allow for waves. The upstream reach and plume can continue beyond this box.")
y=section(388,'Framing and visibility are separate tests',
 'I placed the eye 1.42 m behind the traced rim at the third map pick. Four near-impact samples initially fell outside the frame. I widened the lens and pitched it downward while leaving the eye and the mapped break fixed. For the finished view I projected every falling grid column, then traced rays to 381 points across each of four bands.')
y+=3
for x,k in zip([43,185,268,365,466],['BAND','FRAMED','TERRAIN','WET ONLY','+ WATER']):label(x,y,k,brown)
line(y+7)
for i,(r,b) in enumerate(zip(E['terrain_sightlines'],E['geometry'])):
 y+=25
 for x,k in zip([43,185,268,365,466],[['Crest','69% of flight','97.3% of flight','Pool reference'][i],str(r['in_frame']),str(r['clear_to_5m']),f"{r['wet_clear']} / {r['wet_in_frame']}",f"{b['wet_clear']} / {b['wet_in_frame']}"]):
  text(x,y,k,10.8,'Body')
line(y+9)
y=cap(y+26,'Terrain counts unobstructed rays out of 381, including points across gaps. The two right columns restrict the denominator to the sheet mask at launch and at the sampled station. They compare clear paths over rock alone and with intervening water added. A 5 m tolerance accommodates surface roughness near each endpoint.')
y=par(y+14,'The whole modeled fall fits in frame. Rock ribs, overlapping water and optically thick spray still hide parts of it. Counts measure the chosen geometry before aerosol extinction. No position can guarantee a clear view through the plume.')
done(y)

page(4,'04    /    HYDRAULICS','From the sill to the spray')
pic(43,110,526,140,(560,500,3040,1160))
cap(267,'Detail of the crest. Variations in the water depth and launch speed break up the curved front. Bright lines represent air mixed into the surface, and dark bands indicate water carrying less foam.')
q=E['Q_m3_s']/1e6
y=section(308,'A local share of the regional flow',
 f'The 2D Sicily study reports 20 and 32 m/s maxima and 4.1 and 13.0 million m³/s through the wider region for two different stages [5]. I chose a 3.79 km span within the head, nominal horizontal speed 31 m/s and nominal thickness 39 m. Integrating modeled speed times thickness across the lip, excluding dry slots, gives {q:.2f} million m³/s. This is a local scenario estimate. The regional study does not measure this jet.')
y=section(y,'Gravity and launch conditions',
 'At the nominal depth the Froude number U/√(gh) is 1.58. Water travels faster than shallow gravity waves. For each cross-stream position I use downstream distance U t and elevation z(0) − 0.056 U t − ½ g t², with g = 9.81 m/s². The receiving level starts at −624 m relative to the lip datum and declines 44 m per downstream kilometre. I add roughness to both surfaces.')
y=section(y,'A scale check and a sensitivity test',
 'An ideal 665 m descent at the nominal launch speed takes 11.47 s and carries water 356 m forward. Its drag-free impact speed is 118 m/s. At 500 m those values fall to 9.92 s, 308 m and 104 m/s. Real breakup, rock collisions and entrained air change these figures. In the 48 m/s test the water cleared more of the wall. I chose the slower case to stay closer to the published regional velocities.')
y=section(y,'What happens at impact',
 'The renderer uses a rough receiving surface, foam concentrated near impact and a 10 m grid of illuminated spray. It integrates attenuation along each ray with finer turbulent variation. It does not solve the coupled motion of air, water, sediment and eroding rock. Individual streaks, wave heights and plume density are illustrative.')
done(y)

page(5,'05    /    REVIEW','Reading the image at full size')
pic(43,113,257,174,(2790,1570,3840,2280))
pic(312,113,257,174,(830,985,2010,1785))
cap(304,'Left, debris from the near rim. Right, the main plume. Both details come from the finished frame. The scene contains %.1f million triangles and uses seven rays per pixel.'%(E['triangles']/1e6))
y=section(351,'Geology and surface detail',
 'The hard carbonate setting follows [3]. Early trials left an overly smooth edge and a continuous band of water. I broke the lip into rock ribs, reduced exaggerated fluting near the camera and added chipped, partly buried blocks with fines clustered in patches. Fine normal variation and soft contact shadows reduce faceting. The brown colour is a weathering choice. Local bedding and joint orientations are unknown.')
y=section(y,'Life on the rim',
 'I assumed newly exposed or scoured rock with little retained soil on this narrow ledge. Spray and unstable rubble make a bare patch plausible. The exposure time is unknown. A plant or animal on this particular ledge would be conjectural. A bare ledge says little about inland Sicily.')
y=section(y,'Atmosphere and light',
 'I used 08:30 local apparent solar time, a solar declination of +9° and the modern latitude as a proxy. The low morning light separates the ribs and casts shadows between nearby stones. Thin clouds and a blue distance veil are plausible weather choices. A separate volume dims the waterfall behind drifting spray. Neither cloud cover nor aerosol loading can be recovered for this hour.')
y=section(y,'Remaining visual limits',
 'At native scale the foam pattern in the basin and the parallel falling streaks look the most stylized. The sky and foam use approximate colour and scattering. The result remains a reconstruction.')
done(y)

page(6,'06    /    SOURCES','Evidence and further reading')
sources=[
('García-Castellanos et al.  •  Nature 462 (2009)','The channel across Gibraltar, flood chronology and erosion model.','https://doi.org/10.1038/nature08555'),
('Periáñez & Abril  •  Palaeogeography, Palaeoclimatology, Palaeoecology 424 (2015)','Alboran water-level gradient in the high-flow experiment, Figures 8–10.','https://www.sciencedirect.com/science/article/pii/S0031018215000735'),
('Micallef et al.  •  Scientific Reports 8 (2018)','Noto Canyon morphology, hard limestone, buried approach and cascade interpretation.','https://doi.org/10.1038/s41598-018-19446-3'),
('García-Castellanos et al.  •  Earth-Science Reviews 201 (2020)','Figure 4a–b is the direct source for the plan and CIR-07 picks in survey.json.','https://doi.org/10.1016/j.earscirev.2019.103061'),
('Micallef et al.  •  Communications Earth & Environment 5 (2024)','Field evidence, scenarios on the Sicily sill and simulated regional flows in Figure 6.','https://doi.org/10.1038/s43247-024-01972-w'),
('Roveri, Lugli & Manzi  •  Annual Review of Marine Science 17 (2025)','Critical review of drawdown, refilling and open questions in the flood hypothesis.','https://doi.org/10.1146/annurev-marine-021723-110155'),
('Retallack & Landing  •  Mycologia 106 (2014)','Branching Prototaxites in a Middle Devonian channel deposit at Bellvale.','https://doi.org/10.3852/13-390')]
label(43,116,'SELECT A TITLE TO OPEN THE PAPER')
for i,(title,why,link) in enumerate(sources):
 y=146+i*47
 text(43,y,'[%d]'%(i+1),10,'Mono',brown)
 size=min(11.25,487/fm.stringWidth(title,'Bold',1))
 text(73,y,title,size,'Bold',blue)
 C.linkURL(link,(72,792-y-3,565,792-y+12),relative=0,thickness=0)
 cap(y+15,why,73,495)
line(467)
text(43,497,'Companion frame     /     Bellvale at dusk',17,'Book')
photo=Image.open('Bellvale-dusk.png').convert('RGB')
pic(43,516,245,163.33)
y=par(524,'The revised Devonian view uses broken clouds, distance-dependent haze, warm ground bounce and rougher stream reflections. I varied the curved tips of Prototaxites using the branching reconstruction in [7]. The relative abundance of those shapes remains speculative.',300,269,10.6,14.4)
y=par(y+6,f"The hypothetical lunar geometry is unchanged. The apparent disk is {D['diameter']:.3f}° wide. A mesh scan puts its lower edge {D['clearance_deg']:.3f}° above the ridge. This is one possible evening around 386 Ma.",300,269,10.6,14.4)
cap(716,'Both frames were computed with the Solar Render CPU renderer. The repository includes input parameters, source code, checksummed originals and offline tests.')
done(y)
C.save()
