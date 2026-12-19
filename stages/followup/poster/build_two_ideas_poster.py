from PIL import Image, ImageDraw, ImageFont
import glob, math
G="/usr/share/fonts/truetype/sand-box/google/"
RC=G+"Roboto Condensed/RobotoCondensed-VariableFont_wght.ttf"
MONT=glob.glob(G+"Montserrat/Montserrat-VariableFont*.ttf")[0]
_fc={}
def F(p,s,w):
    k=(p,s,w)
    if k not in _fc:
        f=ImageFont.truetype(p,s); f.set_variation_by_axes([w]); _fc[k]=f
    return _fc[k]
NAVY=(26,38,78); TXT=(22,26,44); SUB=(80,86,108); CREAM=(252,236,211); CORAL=(243,115,80); CORALD=(204,78,46)
GOLD=(202,146,23); GOLDFILL=(250,221,140); BORDER=(200,186,174); WHITE=(255,255,255); TEAL=(42,157,143); TEALD=(24,128,116)
GRAY=(150,152,162); PURPLE=(120,86,170); TEALF=(222,242,238); PURF=(236,228,248); CORALF=(253,232,224)
SLATE=(150,166,196); SLATED=(92,108,142); TUBE=(226,222,214); TUBED=(165,160,152); ODD=(230,96,60); ORD=(30,140,128)
W,H=3072,5461
im=Image.new("RGB",(W,H),CREAM); d=ImageDraw.Draw(im)
def wrap(t,f,maxw):
    out=[];cur=""
    for w in t.split():
        c=(cur+" "+w).strip()
        if f.getlength(c)>maxw and cur: out.append(cur);cur=w
        else: cur=c
    out.append(cur); return out
def para(x,y,t,f,maxw,fill=TXT,lh=None,center=False,draw=True):
    lh=lh or int(f.size*1.22)
    for l in wrap(t,f,maxw):
        if draw: d.text((x,y),l,font=f,fill=fill,anchor="ma" if center else "la")
        y+=lh
    return y
def rich(x,y,segs,maxw,size,lh,fill=TXT,draw=True):
    fr=F(RC,size,400); fbd=F(RC,size,700); sp=fr.getlength(" ")
    cx=x
    for t,b,c in segs:
        for w in t.split():
            f=fbd if b else fr; wl=f.getlength(w)
            if cx>x and cx+wl>x+maxw: cx=x; y+=lh
            if draw: d.text((cx,y),w,font=f,fill=c or fill)
            cx+=wl+sp
    return y+lh
def pill(cx,y,t,fill,fg=WHITE,size=46,h=88,outline=None):
    f=F(MONT,size,800); w=f.getlength(t)+90
    d.rounded_rectangle([cx-w/2,y,cx+w/2,y+h],radius=h//2,fill=fill,outline=outline,width=5 if outline else 0)
    d.text((cx,y+h/2),t,font=f,fill=fg,anchor="mm")
def xicon(cx,cy,r=40):
    d.ellipse([cx-r,cy-r,cx+r,cy+r],fill=CORALD)
    k=r*0.45; d.line([(cx-k,cy-k),(cx+k,cy+k)],fill=WHITE,width=10); d.line([(cx-k,cy+k),(cx+k,cy-k)],fill=WHITE,width=10)
def check(cx,cy,r=40,col=TEAL):
    d.ellipse([cx-r,cy-r,cx+r,cy+r],fill=col)
    d.line([(cx-r*0.45,cy+r*0.02),(cx-r*0.1,cy+r*0.38),(cx+r*0.5,cy-r*0.35)],fill=WHITE,width=10,joint="curve")
def section_head(y,text,col,x=None,size=62):
    x=M if x is None else x
    d.rectangle([x,y+10,x+16,y+80],fill=col)
    d.text((x+42,y+45),text,font=F(MONT,size,800),fill=col if col!=NAVY else NAVY,anchor="lm")
    return y+104
M=110; CW=W-2*M
# ---------- HEADER ----------
def header(draw=True):
    y=168
    if draw: pill(W//2,46,"UNTESTED HYPOTHESES · OPEN DATA",GOLDFILL,fg=NAVY,size=46,h=88)
    ft=F(MONT,120,800)
    for l in ["CHR10 MYSTERY STRETCH:","WHERE DID IT COME FROM?"]:
        if draw: d.text((W//2,y),l,font=ft,fill=WHITE,anchor="ma")
        if ft.getlength(l)>CW: print("TITLE WIDE",l)
        y+=142
    sub="Two ideas, shown on the same timeline. Both are untested hypotheses."
    hook="A 34,000-letter stretch of DNA on chromosome 10, carried by some Africans, closely matches a Siberian Denisovan."
    y=para(W//2,y+10,sub,F(MONT,54,600),CW-100,fill=GOLDFILL,lh=68,center=True,draw=draw)
    y=para(W//2,y+14,hook,F(RC,54,400),CW-200,fill=(214,222,240),lh=66,center=True,draw=draw)
    return y
HB=int(header(False)+36)
d.rectangle([0,0,W,HB],fill=NAVY); header(True)
y=HB+32
# ---------- LEGEND ----------
def tube(pts,stripes,base=TUBE,edge=TUBED,w=54):
    d.line(pts,fill=edge,width=w+10,joint="curve")
    for p in (pts[0],pts[-1]):
        d.ellipse([p[0]-(w+10)/2,p[1]-(w+10)/2,p[0]+(w+10)/2,p[1]+(w+10)/2],fill=edge)
    d.line(pts,fill=base,width=w,joint="curve")
    for p in (pts[0],pts[-1]):
        d.ellipse([p[0]-w/2,p[1]-w/2,p[0]+w/2,p[1]+w/2],fill=base)
    offs={1:[0],2:[-10,10]}.get(len(stripes),[0])
    for c,o in zip(stripes,offs):
        q=[(a+o,b+o) for a,b in pts]
        d.line(q,fill=c,width=14,joint="curve")
ly=y+4
items=[("odd DNA version",[ODD],TUBE,TUBED),("ordinary DNA version",[ORD],TUBE,TUBED),("ghost group",[],PURF,PURPLE),("Population B",[],(214,222,238),SLATE)]
lf=F(RC,50,700)
tot=sum(130+lf.getlength(t)+90 for t,_,_,_ in items)-90
lx=(W-tot)/2
for t,st,b,e in items:
    tube([(lx+20,ly+36),(lx+100,ly+36)],st,base=b,edge=e,w=42)
    d.text((lx+140,ly+36),t,font=lf,fill=TXT,anchor="lm"); lx+=130+lf.getlength(t)+90
y=ly+94
# ---------- PANELS ----------
GUT=330; PG=36
pw=(CW-GUT-PG*2)//2
P1=M+GUT+PG; P2=P1+pw+PG
TITLEH=176; BADGEH=80
SUBS=[[("No new group. Both DNA versions ride along together inside",False,None),("Population A.",True,None),("Chance decides who keeps which.",False,None)],
      [("A separate",False,None),("ghost group",True,PURPLE),("branches off in the Homo erectus era (~1.1–1.4 million years ago), apart from both Population A and B, then mixes in twice.",False,None)]]
SS=48; SLH=60
subh=max(rich(0,0,s,pw-80,SS,SLH,draw=False) for s in SUBS)
TT=y+TITLEH+24+BADGEH+24+subh+34
TH=1850; TMAX=1.7
def Y(t):
    if t>=0.8: return TT+(TMAX-t)/(TMAX-0.8)*TH*0.37
    return TT+TH*0.37+(0.8-t)/0.8*TH*0.63
TB=Y(0)
NOTES=[[("The odd version is kept by chance in",False,None),("some Africans",True,None),("and in",False,None),("Denisovans.",True,None),("Neanderthals and most people keep the ordinary version.",False,None)],
       [("Might be the same unknown old group already suspected inside the Denisovan genome (Prüfer 2014). Closest to the",False,None),("“Later ghost line”",True,PURPLE),("on Ryan’s Hominin Atlas. African copies trace back to one ancestor",False,None),("~205,000–265,000 years ago.",True,None)]]
NS=48; NLH=60
LABH=142
noteh=max(rich(0,0,s,pw-80,NS,NLH,draw=False) for s in NOTES)
PB=TB+LABH+20+noteh+30
d.rounded_rectangle([M,y,P2+pw,PB],radius=40,fill=(255,250,242))
for P,col,t1,t2,badge,bcol,bfill in [(P1,TEAL,"IDEA 1 (FRONT-RUNNER):","AN ANCIENT LEFTOVER","FAVORED BY THE GENOME-WIDE COUNT",TEALD,TEALF),
                                     (P2,PURPLE,"IDEA 2:","A GHOST COUSIN GROUP","NOT SUPPORTED BY THE GENOME-WIDE COUNT",SUB,(234,234,238))]:
    d.rounded_rectangle([P,y,P+pw,PB],radius=40,fill=WHITE,outline=col,width=8)
    d.rounded_rectangle([P,y,P+pw,y+TITLEH],radius=40,fill=col); d.rectangle([P,y+TITLEH-40,P+pw,y+TITLEH],fill=col)
    for k,t in enumerate([t1,t2]):
        f=F(MONT,56,800); d.text((P+pw/2,y+56+k*68),t,font=f,fill=WHITE,anchor="mm")
        if f.getlength(t)>pw-60: print("PANEL TITLE WIDE",t)
    bf=F(MONT,36,800); bw=bf.getlength(badge)+66
    if bw>pw-40: print("BADGE WIDE",badge)
    by=y+TITLEH+24
    d.rounded_rectangle([P+pw/2-bw/2,by,P+pw/2+bw/2,by+BADGEH],radius=BADGEH//2,fill=bfill,outline=bcol,width=5)
    d.text((P+pw/2,by+BADGEH/2),badge,font=bf,fill=bcol,anchor="mm")
rich(P1+40,y+TITLEH+24+BADGEH+24,SUBS[0],pw-80,SS,SLH)
rich(P2+40,y+TITLEH+24+BADGEH+24,SUBS[1],pw-80,SS,SLH)
for P in (P1,P2):
    d.rectangle([P+8,Y(1.7)-16,P+pw-8,Y(1.0)],fill=(246,240,228))
    d.rectangle([P+8,Y(0.7),P+pw-8,Y(0.4)],fill=(240,236,250))
d.rectangle([M+10,Y(1.7)-16,P1-10,Y(1.0)],fill=(246,240,228))
d.rectangle([M+10,Y(0.7),P1-10,Y(0.4)],fill=(240,236,250))
def dash(yv,col=(170,166,160),w=5):
    d.line([(P1-60,yv),(P1-14,yv)],fill=col,width=w)
    for P in (P1,P2):
        x0=P+12; x1=P+pw-12
        x=x0
        while x<x1:
            d.line([(x,yv),(min(x+28,x1),yv)],fill=col,width=w); x+=50
for t in (1.5,0.3): dash(Y(t))
dash(TB,col=NAVY,w=7)
gx=M+28; gw=GUT-38
def glab(yc,lines):
    hs=[]
    for k,(t,b,c) in enumerate(lines):
        f=F(RC,42 if k==0 else 38,700 if b else 400); hs.append((wrap(t,f,gw),f,c))
    tot=sum(len(l)*(f.size+5) for l,f,c in hs); yy=yc-tot/2
    for ls,f,c in hs:
        for l in ls: d.text((gx,yy),l,font=f,fill=c); yy+=f.size+5
d.text((gx,TT-90),"YEARS AGO",font=F(MONT,38,800),fill=NAVY)
glab((Y(1.7)+Y(1.0))/2+48,[("Homo erectus era",True,GOLD)])
glab(Y(1.5),[("~1.5 million",True,NAVY),("Population A and B split",False,SUB)])
glab(Y(1.0),[("1 million",True,NAVY)])
glab(Y(0.55),[("0.4–0.7 million",True,NAVY),("Neanderthal and Denisovan split",False,SUB)])
glab(Y(0.3),[("~300,000",True,NAVY),("Population A and B rejoin",False,SUB)])
glab(TB,[("TODAY",True,NAVY)])
# ---------- TREES ----------
def X(P,f): return P+f*pw
def path(P,pts): return [(X(P,a),Y(t)) for a,t in pts]
BOTH=[ODD,ORD]
def tree(P,ghost):
    o = [ORD] if ghost else BOTH
    tube(path(P,[(0.5,1.7),(0.5,1.5)]),o)
    tube(path(P,[(0.5,1.5),(0.1,1.5),(0.1,0.3),(0.32,0.3)]),[],base=(214,222,238),edge=SLATE)
    tube(path(P,[(0.5,1.5),(0.5,0.8)]),o)
    if ghost:
        tube(path(P,[(0.5,1.25),(0.92,1.25),(0.92,0.2)]),[ODD],base=PURF,edge=PURPLE)
    tube(path(P,[(0.5,0.8),(0.68,0.8),(0.68,0.55)]),o)
    tube(path(P,[(0.68,0.55),(0.58,0.55),(0.58,0.04)]),[ORD])
    if ghost:
        tube(path(P,[(0.68,0.55),(0.79,0.55),(0.79,0.45)]),[ORD]); tube(path(P,[(0.79,0.45),(0.79,0.05)]),BOTH)
        tube(path(P,[(0.5,0.8),(0.32,0.8),(0.32,0.235)]),[ORD]); tube(path(P,[(0.32,0.235),(0.32,0.07)]),BOTH)
    else:
        tube(path(P,[(0.68,0.55),(0.79,0.55),(0.79,0.05)]),[ODD])
        tube(path(P,[(0.5,0.8),(0.32,0.8),(0.32,0.07)]),BOTH)
    tube(path(P,[(0.32,0.07),(0.18,0.07),(0.18,0.0)]),[ORD])
    tube(path(P,[(0.32,0.07),(0.42,0.07),(0.42,0.0)]),BOTH)
    lf=F(RC,42,700)
    d.text((X(P,0.1)+48,Y(1.38)),"Population B",font=lf,fill=SLATED)
    d.text((X(P,0.5)-44,Y(1.06)),"Population A",font=lf,fill=SUB,anchor="ra")
    if ghost:
        d.text((X(P,0.92)-48,Y(1.13)),"Ghost cousin group",font=F(RC,44,700),fill=PURPLE,anchor="ra")
        d.text((X(P,0.92)-48,Y(1.13)+50),"branches off",font=F(RC,38,400),fill=PURPLE,anchor="ra")
        d.text((X(P,0.92)-48,Y(1.13)+94),"~1.1–1.4 million",font=F(RC,38,400),fill=PURPLE,anchor="ra")
        def arr(x0,yv,x1,col,w=15,head=38):
            dirn=1 if x1>x0 else -1
            d.line([(x0,yv),(x1-dirn*head,yv)],fill=WHITE,width=w+12)
            d.line([(x0,yv),(x1-dirn*head,yv)],fill=col,width=w)
            d.polygon([(x1,yv),(x1-dirn*head,yv-head*0.65),(x1-dirn*head,yv+head*0.65)],fill=col,outline=WHITE)
        arr(X(P,0.92)-32,Y(0.45),X(P,0.79)+34,PURPLE)
        for k,l in enumerate(["mixes into","Denisovan","ancestors"]):
            d.text((X(P,0.685),Y(0.45)-54+k*40),l,font=F(RC,38,700),fill=PURPLE,anchor="ma")
        arr(X(P,0.92)-32,Y(0.235),X(P,0.32)+34,PURPLE)
        d.text((X(P,0.45),Y(0.235)+28),"mixes into",font=F(RC,38,700),fill=PURPLE,anchor="ma")
        d.text((X(P,0.45),Y(0.235)+70),"Africans",font=F(RC,38,700),fill=PURPLE,anchor="ma")
        d.text((X(P,0.92),Y(0.2)+44),"vanished",font=F(RC,36,400),fill=PURPLE,anchor="ma")
    else:
        d.text((X(P,0.79)+42,Y(0.42)),"keeps the",font=F(RC,38,700),fill=ODD)
        d.text((X(P,0.79)+42,Y(0.42)+44),"odd version",font=F(RC,38,700),fill=ODD)
        d.text((X(P,0.58)+42,Y(0.42)),"keeps the",font=F(RC,38,700),fill=ORD)
        d.text((X(P,0.58)+42,Y(0.42)+44),"ordinary",font=F(RC,38,700),fill=ORD)
        d.text((X(P,0.5)+48,Y(1.22)),"both versions",font=F(RC,38,700),fill=TXT)
        d.text((X(P,0.5)+48,Y(1.22)+44),"ride along",font=F(RC,38,700),fill=TXT)
    leaves=[(0.18,"Most people","ordinary only",ORD),(0.42,"Africans","~13% odd",ODD),(0.62,"Neanderthals","ordinary",ORD),(0.84,"Denisovans","odd",ODD)]
    for f_,a,b,col in leaves:
        d.text((X(P,f_),TB+24),a,font=F(RC,42,700),fill=TXT,anchor="ma")
        d.text((X(P,f_),TB+76),b,font=F(RC,38,700),fill=col,anchor="ma")
tree(P1,False); tree(P2,True)
rich(P1+40,TB+LABH+20,NOTES[0],pw-80,NS,NLH)
rich(P2+40,TB+LABH+20,NOTES[1],pw-80,NS,NLH)
d.text((P2+pw-20,PB+8),"Timeline spacing not exactly to scale.",font=F(RC,34,400),fill=SUB,anchor="ra")
y=PB+84
# ---------- RESULT BOX ----------
RES=[[("A 1% mixing event would leave about",False,None),("200–800",True,PURPLE),("stretches like this one. The real genome has about",False,None),("0–25,",True,TEALD),("which fits luck alone (about 5–30). 10 of the 12 found match Neanderthals as well as Denisovans.",False,None)],
     [("Against",False,None),("362 random same-size stretches,",True,None),("chr10 ranks",False,None),("#2 (oldest 0.3% of the genome),",True,None),("yet a couple hundred stretches that old are expected across the whole genome.",False,None)],
     [("The evidence now favors Idea 1 (ancient leftover).",True,TEALD),("Still an untested hypothesis.",False,SUB)]]
RS=54; RLH=68
rh=sum(rich(0,0,r,CW-240,RS,RLH,draw=False)+12 for r in RES)
boxh=54+82+rh+26
d.rounded_rectangle([M,y,W-M,y+boxh],radius=42,fill=TEALF,outline=TEAL,width=8)
check(M+86,y+88,r=44)
d.text((M+160,y+88),"GENOME-WIDE COUNT & RANKING RESULT",font=F(MONT,62,800),fill=TEALD,anchor="lm")
yy=y+152
for r in RES:
    d.ellipse([M+104,yy+22,M+124,yy+42],fill=TEAL)
    yy=rich(M+160,yy,r,CW-240,RS,RLH)+12
if yy>y+boxh-10: print("RESULT OVERFLOW",yy,y+boxh)
y=y+boxh+58
# ---------- KNOWN (LEFT) / RULED OUT + CLOSING CHECKS (RIGHT) ----------
KN=[[("Living people:",True,NAVY),("about 13% of African copies carry it, plus a few Middle Eastern people with African roots. Nobody else living today. No genes inside.",False,None)],
    [("Ancient Africa (odd version):",True,ODD),("seen directly in Shum Laka, Cameroon (~7,800 years ago), Kisese II, Tanzania (~7,000), South Africa (~2,000 & ~355) and Ballito Bay (~1,900).",False,None)],
    [("Ancient Africa (ordinary only):",True,ORD),("Mota, Ethiopia (~4,500) and 4 ancient North Africans carry only the ordinary version.",False,None)],
    [("Ancient cousins:",True,NAVY),("closest match is the Siberian (Altai) Denisovan. All",False,None),("3 high-quality Neanderthals",True,None),("(Vindija, Altai, Chagyrskaya) carry only the ordinary version.",False,None)]]
RO=[[("Early modern humans passing it to Denisovans.",False,None)],
    [("Recent Papuan-style Denisovan mixing.",False,None)],
    [("The ordinary version coming from Population B.",False,None)]]
CC=[[("Not flipped or copied DNA.",False,None)],
    [("Not a fast-changing spot:",True,None),("changes 21% slower than average vs. chimps. The ~4.2–4.8 million-year age still holds (dates the DNA versions, not any group).",False,None)],
    [("Shuffling there is below average,",True,None),("with no sign nature is holding onto both versions.",False,None)]]
KS=50; KLH=62
cw1=int(CW*0.515); cw2=CW-cw1-40
h1=124+sum(rich(0,0,k,cw1-130,KS,KLH,draw=False)+16 for k in KN)+24
h2=120+sum(rich(0,0,k,cw2-145,KS,KLH,draw=False)+14 for k in RO)+20+104+sum(rich(0,0,k,cw2-145,KS,KLH,draw=False)+14 for k in CC)+24
kh=max(h1,h2)
d.rounded_rectangle([M,y,M+cw1,y+kh],radius=40,fill=WHITE,outline=BORDER,width=5)
d.rounded_rectangle([M+cw1+40,y,W-M,y+kh],radius=40,fill=WHITE,outline=BORDER,width=5)
section_head(y+18,"WHAT WE KNOW SO FAR",NAVY,x=M+30,size=58)
yy=y+128
for k in KN:
    d.ellipse([M+56,yy+18,M+74,yy+36],fill=NAVY); yy=rich(M+98,yy,k,cw1-130,KS,KLH)+16
if yy>y+kh: print("KNOWN OVERFLOW",yy,y+kh)
rx=M+cw1+40
section_head(y+18,"RULED OUT",CORALD,x=rx+30,size=58)
yy=y+124
for k in RO:
    xicon(rx+68,yy+24,r=26); yy=rich(rx+112,yy,k,cw2-145,KS,KLH)+14
yy+=12
d.line([(rx+36,yy),(W-M-36,yy)],fill=(232,226,218),width=4)
yy+=14
section_head(yy,"CLOSING CHECKS PASSED",TEALD,x=rx+30,size=54)
yy+=104
for k in CC:
    check(rx+68,yy+24,r=26,col=TEAL); yy=rich(rx+112,yy,k,cw2-145,KS,KLH)+14
if yy>y+kh: print("RIGHT OVERFLOW",yy,y+kh)
y=y+kh+44
# ---------- FOOTER ----------
fy=max(y,H-218)
d.rectangle([0,fy,W,H],fill=NAVY)
fl=["Untested hypotheses · Sources: Cousins 2025; Prüfer 2014; Durvasula & Sankararaman 2020; Ragsdale 2023; Meyer 2012;",
    "Lipson 2020/2022; Llorente 2015; Skoglund 2017; Schlebusch 2017; Mafessoni 2020. Open data: gnomAD, 1000 Genomes,",
    "MPI-EVA, HapMap map & Ensembl EPO. Denisovans, Neanderthals and the ghost group were ancient human groups."]
for k,l in enumerate(fl):
    f=F(RC,42,700 if k==0 else 400)
    if f.getlength(l)>W-120: print("FOOT WIDE",k,f.getlength(l))
    d.text((W//2,fy+34+k*56),l,font=f,fill=WHITE if k==0 else (200,210,230),anchor="ma")
print("y_end",y,"footer",fy,"text_end",fy+34+3*56,"H",H)
im.save("chr10_two_ideas_poster.png")
ph=im.copy(); ph.thumbnail((1080,1920)); ph.save("chr10_two_ideas_poster_phone.jpg",quality=88)
for i,(a,b) in enumerate([(0,1900),(1800,3700),(3600,5461)]):
    im.crop((0,a,W,b)).resize((1024,(b-a)//3)).save(f"/tmp/ti_p{i}.png")
