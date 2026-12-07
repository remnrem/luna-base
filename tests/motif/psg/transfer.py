import csv,os,sys,collections,statistics as st
sys.argv=[sys.argv[0]]; exec(open('assess.py').read().split('out=[]')[0])
IDS=['shhs1-200167','shhs1-201924','shhs1-200001','shhs1-202310']
for src in ['shhs1-200167','shhs1-201924']:
  for rn in ['F','T']:
    d=f'tr/app_{src}_rn{rn}'
    print(f"\n== motifs from {src} applied unchanged, renorm={rn}   cells: N / FOLD(iaaft) / RESP,AROUS,DESAT overlap ratio vs base")
    tab=collections.defaultdict(dict)
    for sid in IDS:
        M={r['MOTIF']:r for r in rd(f'{d}/{sid}/MOTIF_MOTIF.txt')}
        O=collections.defaultdict(list)
        for r in rd(f'{d}/{sid}/MOTIF_MOTIF_OCC.txt'): O[r['MOTIF']].append((float(r['START']),float(r['STOP'])))
        g,_=ann(sid)
        for mid,r in M.items():
            m=float(r['DUR']); occ=O[mid]
            rat=[]
            for k in ['RESP','AROUS','DESAT']:
                ob=st.mean(hit(a,b,g[k]) for a,b in occ) if occ else float('nan'); bs=base(sid,m,k)
                rat.append(ob/bs if bs>0 else float('nan'))
            tab[mid][sid]=(int(r['N']),float(r.get('FOLD','nan')),rat,m)
    print(f"{'motif':5s} {'dur':>4s} | "+" | ".join(f"{s+(' (src)' if s==src else ''):^27s}" for s in IDS))
    for mid in sorted(tab,key=lambda x:int(x[1:])):
        cells=[]
        for s in IDS:
            if s in tab[mid]:
                n,f,rat,m=tab[mid][s]; cells.append(f"{n:4d} {f:5.2f} {rat[0]:4.1f},{rat[1]:4.1f},{rat[2]:4.1f}")
            else: cells.append(f"{'-':^27s}")
        print(f"{mid:5s} {tab[mid][IDS[0]][3]:4.0f} | "+" | ".join(cells))
