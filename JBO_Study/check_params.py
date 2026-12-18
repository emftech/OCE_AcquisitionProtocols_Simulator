# Consistency check of the computed SBM/MB parameters against the theory and the experiments
Ts={'SS':5e-6,'SD':20e-6}
rows=[# label, f_nominal, P, N_A, N_turn, N_F, N_phi, N_B
('Sim B 1000 Hz',1000,50,350,50,50,4,21),('Sim B 1250 Hz',1250,40,350,10,40,4,21),
('Sim B 1515 Hz',1515,33,346,50,44,3,21),('Sim B 2000 Hz',2000,25,350,50,50,2,41),
('Exp 30-11 test 1515 Hz',1515,33,346,50,44,3,21),
('Exp IN06en10 1515 Hz',1515,33,346,50,66,3,21),('Exp IE06en10 1000 Hz',1000,50,350,50,100,4,31),('Exp IE06en10 1515 Hz',1515,33,346,50,66,3,31)]
for lab,f,P,NA,Nt,NF,Nph,NB in rows:
    T=P*Ts['SD']; S=NA+Nt; k=S/P; NP=NF*Nph/P
    print(f"{lab:24s} f_exc={1/T:8.2f} Hz  S/P={k:5.2f} {'OK' if S%P==0 else 'FAIL'}  N_P={NP:5.2f} {'OK' if abs(NP-round(NP))<1e-9 else 'FAIL'}  dy={12/(NB-1):.3f} mm")
for f,c in [(1000,3.95),(1515,4.33),(2000,4.60),(1515,7.06)]:
    for NB in (11,21,31,41):
        dy=12/(NB-1); print(f"  c={c} f={f} lambda={c/f*1e3:.2f} mm NB={NB} lambda/dy={c/f*1e3/dy:.2f} {'OK' if c/f*1e3/dy>=2 else 'ALIAS'}")
for sysn,ts in Ts.items():
    print(sysn,'MB time per meridian',100*500*ts,'s; vmax',1.31e-6/(4*1.39*ts)*1e3,'mm/s')
