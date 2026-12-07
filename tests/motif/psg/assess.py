# usage: assess.py <motif-output-dir> [<motif-output-dir> ...]
# For each subject/motif: fold under each null, and overlap of occurrences
# with scored event classes / stages, relative to the same quantity for all
# valid windows of that duration (base rate).
import csv,sys,os,collections,statistics as st
def rd(f): return list(csv.DictReader(open(f),delimiter='\t')) if os.path.exists(f) else []
GROUPS={'RESP':['Hypopnea|Hypopnea','Obstructive_apnea|Obstructive_Apnea','Central_apnea|Central_Apnea','SDO:HypopneaFinding','SDO:ObstructiveApneaFinding','SDO:CentralApneaFinding'],
        'AROUS':['Arousal|Arousal','Arousal_resulting_from_Chin_EMG|Arousal_CHESHIRE','SDO:SleepArousalFinding'],
        'DESAT':['SpO2_desaturation|SpO2_desaturation','SDO:HemoglobinOxygenDesaturationFinding'],
        'N3':['N3','SDO:NonRapidEyeMovementSleep_N3'],'REM':['R','SDO:RapidEyeMovementSleep'],
        'N2':['N2','SDO:NonRapidEyeMovementSleep_N2'],'N1':['N1','SDO:NonRapidEyeMovementSleep_N1']}
EXCL=['W','SDO:WakeState','SpO2_artifact|SpO2_artifact','SignalArtifactEvent']
annc={}
def ann(sid):
    if sid in annc: return annc[sid]
    g=collections.defaultdict(list); ex=[]
    for r in rd(f'ann/{sid}/ANNOTS_ANNOT_INST_T.txt'):
        a,b=float(r['START']),float(r['STOP'])
        for k,v in GROUPS.items():
            if r['ANNOT'] in v: g[k].append((a,b))
        if r['ANNOT'] in EXCL: ex.append((a,b))
    annc[sid]=(g,ex); return annc[sid]
def ov(a,b,iv):  # overlap seconds
    return sum(max(0,min(b,y)-max(a,x)) for x,y in iv)
def hit(a,b,iv,frac=0.0):
    return any(min(b,y)>max(a,x) for x,y in iv)
dur_end={}
def base(sid,m,key):
    k=(sid,m,key)
    if k in dur_end: return dur_end[k]
    g,ex=ann(sid); T=max(y for k2 in g for x,y in g[k2])
    # sample valid window starts every 5 s
    n=h=0; t=0
    while t+m<T:
        if not hit(t,t+m,ex): n+=1; h+=hit(t,t+m,g[key])
        t+=5
    dur_end[k]=h/max(n,1); return dur_end[k]
out=[]
for d in sys.argv[1:]:
    for sid in sorted(os.listdir(d)):
        M={r['MOTIF']:r for r in rd(f'{d}/{sid}/MOTIF_MOTIF.txt')}
        N=collections.defaultdict(dict)
        for r in rd(f'{d}/{sid}/MOTIF_MOTIF_NULL.txt'): N[r['MOTIF']][r['NULL']]=r
        O=collections.defaultdict(list)
        for r in rd(f'{d}/{sid}/MOTIF_MOTIF_OCC.txt'): O[r['MOTIF']].append((float(r['START']),float(r['STOP'])))
        TP=collections.defaultdict(lambda: collections.defaultdict(dict))
        for r in rd(f'{d}/{sid}/MOTIF_CH_MOTIF_SEC.txt'): TP[r['MOTIF']][r['CH']][float(r['SEC'])]=float(r['T'])
        g,_=ann(sid)
        print(f"\n== {d} {sid}")
        print(f"{'motif':5s} {'dur':>4s} {'N':>4s} {'fold':>6s} {'f_shift':>7s} {'soft':>5s} | " + " ".join(f"{k:>11s}" for k in ['RESP','AROUS','DESAT','N3','REM']) + " | top template deviations (feature:sign@sec)")
        for mid,r in sorted(M.items(),key=lambda x:(float(x[1]['DUR']),int(x[0][1:]))):
            m=float(r['DUR']); occ=O[mid]
            cells=[]
            for key in ['RESP','AROUS','DESAT','N3','REM']:
                ob=st.mean(hit(a,b,g[key]) for a,b in occ) if occ else 0
                bs=base(sid,m,key)
                cells.append(f"{ob:4.2f}/{bs:4.2f}{'*' if bs>0 and ob/bs>1.5 else ' '}")
            dev=[]
            for c,s in TP[mid].items():
                v=max(s.values(),key=abs); t=[k for k in s if s[k]==v][0]
                dev.append((abs(v),f"{c}{'+' if v>0 else '-'}@{int(t)}"))
            dev=" ".join(x for _,x in sorted(dev,reverse=True)[:4])
            fs=N[mid].get('shift',{}).get('FOLD','NA')
            print(f"{mid:5s} {m:4.0f} {r['N']:>4s} {float(r.get('FOLD','nan')):6.2f} {float(fs):7.2f} {float(r.get('SOFT','nan')):5.2f} | " + " ".join(cells) + " | " + dev)
