"""Run every homogeneous case in SRAC-PIJ and compare with the exact (matrix) k of the MCMR library data.
python run_all.py --lib <folder with index.json>   (folder made by MCMR/tools/srac/extract_srac_public.py)
"""
import argparse, csv, os, sys, types, warnings, json
import numpy as np
import srac_homog as h
ap=argparse.ArgumentParser();ap.add_argument("--lib",required=True);ap.add_argument("--mcmr",default=r"C:\SRACW\MCMR");a_=ap.parse_args()
p=types.ModuleType("mcmr");p.__path__=[os.path.join(a_.mcmr,"mcmr")];sys.modules["mcmr"]=p
c=types.ModuleType("mcmr._mcmr_cpp");c.canonical_material_name=lambda s:s.capitalize();sys.modules["mcmr._mcmr_cpp"]=c
from mcmr.srac import SracLibrary
warnings.simplefilter("ignore");L=SracLibrary(a_.lib);NG=107
D=4.8e-2
CASES=[(n,[(n,None,D)],T) for n in("U233","U235","U238","Pu239","Pu240","Pu241") for T in(293.15,900.)]
M=[("H1",None),("H1","H2O"),("Be9",None),("C12",None),("C12","graphite"),("O16",None),("Na23",None),("Al27",None),("Fe56",None),("Zr",None)]
CASES+=[(f"U235+{m}{'('+b+')' if b else ''}",[("U235",None,4e-4),(m,b,4e-2)],T) for m,b in M for T in(293.15,640.)]
def kphi(t,S,P):
    A=np.diag(t)-S.T;w,v=np.linalg.eig(np.linalg.solve(A,P.T));i=w.real.argmax();f=np.abs(v[:,i].real);return w[i].real,f/f.sum()
rows=[];spec={}
for name,nucs,T in CASES:
    zz=[(L._entry(n,b)[1]["srac_thermal"],N) for n,b,N in nucs]
    out={}
    for dil in(True,False):
        tag="".join(ch for ch in name if ch.isalnum())[:12]+f"_{T:g}_{'d' if dil else 's'}"
        r=h.run(tag,zz,T,dilute=dil);m=r["macro"]
        if not m: print(name,T,dil,"GAGAL",r["tail"][-200:]);out=None;break
        I,F=h.read_member(os.path.join(r["dir"],"MACROWRK","MIXTA01M"))if os.path.exists(os.path.join(r["dir"],"MACROWRK","MIXTA01M")) else((),())
        E=np.zeros((NG,NG));q=g=0
        while q<len(I):
            for j in range(I[q+1]):E[g,g-I[q]+1+j]=F[q+10+j]
            q+=10+I[q+1];g+=1
        S=np.array(m["scatter"]);t=np.array(m["total"]);P=np.outer(m["nufis"],m["chi"])
        kf,ph=kphi(t,S,P);k11,_=kphi(t,S-E,P)
        fl=[x for x in os.listdir(os.path.join(r["dir"],"FLUX")) if x=="HOMOA002"];pe=float("nan")
        if fl:
            v=np.array(h.read_member(os.path.join(r["dir"],"FLUX",fl[0]))[1]);
            assert len(v)==7*NG; v=v.reshape(NG,7)   # 107 groups x 7 regions
            vol=np.array(h.read_member(os.path.join(r['dir'],'FLUX','HOMOAVOL'))[1])
            cand=[v.sum(1),v.reshape(7,NG).sum(0)]; v=min(cand,key=lambda y:np.abs(y/y.sum()-ph).max())
            v=v/v.sum();pe=np.abs(v-ph).max()/ph.max()
        out[dil]=(r["k"],r["residue"],kf,k11,pe,r["end"])
    if out is None: continue
    t=np.zeros(NG);S=np.zeros((NG,NG));P=S.copy()
    for n,b,N in nucs:
        i=L.isotope(n,T,b);X=np.array(i.chi_scatter);rs=X.sum(1,keepdims=True)
        t+=N*np.array(i.sigma_t);S+=N*np.array(i.sigma_s)[:,None]*X/np.where(rs>0,rs,1)
        if i.chi_fission:
            ch=np.array(i.chi_fission);P+=N*np.outer(np.array(i.nu)*np.array(i.sigma_f),ch/ch.sum())
    kl,ph=kphi(t,S,P);d,s=out[True],out[False]
    rows.append(dict(kasus=name,T_K=T,k_PIJ_dilute=d[0],residue=d[1],k_matriks_SRAC=round(d[2],6),k_SRAC_n2n_1to1=round(d[3],6),k_ref_MCMR=round(kl,6),
        d_data_pcm=round((kl-d[3])*1e5,1),d_n2n_pcm=round((d[2]-d[3])*1e5,1),k_PIJ_selfshielded=s[0],d_selfshield_pcm=round((s[2]-d[2])*1e5,1),flux_dev=d[4],selesai=d[5] and s[5]))
    spec[f"{name}@{T:g}"]=dict(k_ref=kl,flux=ph.tolist())
    print(f"{name:20s} {T:7.2f} PIJ {d[0]} mtx {d[2]:.6f} 1-1 {d[3]:.6f} MCMRref {kl:.6f} | data {(kl-d[3])*1e5:+.1f} n2n {(d[2]-d[3])*1e5:+.1f} shield {(s[2]-d[2])*1e5:+.0f} pcm | PIJ-mtx {(d[0]-d[2])*1e5:+.1f} flux {d[4]:.1e} res {d[1]:.0e}",flush=True)
with open(os.path.join(h.HERE,"hasil.csv"),"w",newline="") as fh: w=csv.DictWriter(fh,rows[0].keys());w.writeheader();w.writerows(rows)
json.dump(dict(group_bounds_eV=L.group_energy_bounds_eV,cases=[dict(name=n,nuclides=x,T=T,**spec[f"{n}@{T:g}"]) for n,x,T in CASES if f"{n}@{T:g}" in spec]),open(os.path.join(h.HERE,"referensi.json"),"w"))
