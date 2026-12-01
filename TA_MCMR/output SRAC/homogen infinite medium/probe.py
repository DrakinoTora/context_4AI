import sys; M=r"C:\Users\Hype\AppData\Local\Temp\claude\a57a2ee795c4bdc8\b2811b11-ced7-4140-98f5-91352bec93a3\scratchpad"
import types,importlib.util,os,warnings
import numpy as np, srac_homog as h
# load mcmr.srac without the compiled extension (only a name lookup is stubbed)
p=types.ModuleType("mcmr");p.__path__=[r"C:\SRACW\MCMR\mcmr"];sys.modules["mcmr"]=p
c=types.ModuleType("mcmr._mcmr_cpp");c.canonical_material_name=lambda s:s.capitalize();sys.modules["mcmr._mcmr_cpp"]=c
from mcmr.srac import SracLibrary
L=SracLibrary(M+r"\lib")
def mix(nucs,T,bound={}):
    ng=107;r=dict(total=np.zeros(ng),fission=np.zeros(ng),nufis=np.zeros(ng),absorb=np.zeros(ng),S=np.zeros((ng,ng)));P=np.zeros((ng,ng))
    for n,N in nucs:
        i=L.isotope(n,T,bound.get(n));t,s,f,nu=map(np.array,(i.sigma_t,i.sigma_s,i.sigma_f,i.nu))
        X=np.array(i.chi_scatter);rs=X.sum(1,keepdims=True);X=X/np.where(rs>0,rs,1)
        r['total']+=N*t;r['fission']+=N*f;r['nufis']+=N*nu*f;r['absorb']+=N*(t-s);r['S']+=N*s[:,None]*X
        if i.chi_fission: 
            ch=np.array(i.chi_fission);P+=N*np.outer(nu*f,ch/ch.sum())
    r['P']=P;return r
def k_of(t,S,P):
    # dominant eigenvalue of P^T (T - S^T)^-1
    A=np.diag(t)-S.T
    return max(np.linalg.eigvals(np.linalg.solve(A,P.T)).real)
def k_mcmr(r): return k_of(r['total'],r['S'],r['P'])
def k_srac(m,ob=False):
    t=np.array(m['total']);S=np.array(m['scatter']);P=np.outer(m['nufis'],m['chi'])
    if ob: # (n,2n) as 1-to-1: rescale rows to total-absorb
        rs=S.sum(1);w=t-np.array(m['absorb']);S=S*np.where(rs>0,w/np.where(rs>0,rs,1),0)[:,None]
    return k_of(t,S,P)
if __name__=="__main__":
  for dil in(True,False):
    r=h.run("t",[("U050",4.8e-2)],293.15,dilute=dil)
    print("dilute",dil,r['k'],r['residue'],r['end'])
    if not r['macro']: print(r['tail']);continue
    m=r['macro'];x=mix([("U235",4.8e-2)],293.15)
    print(" k from macro %.6f  1-1 %.6f  library %.6f"%(k_srac(m),k_srac(m,True),k_mcmr(x)))
    for q in("total","fission","nufis","absorb"):
        a=np.array(m[q]);b=x[q];e=np.abs(a/b-1);print("  ",q,"max rel %.2e at g%d; fast %.2e thermal %.2e"%(e.max(),e.argmax()+1,e[:62].max(),e[62:].max()))
    print("   scatter row-sum rel max",np.abs(np.array(m['scatter']).sum(1)/x['S'].sum(1)-1)[:].max(), "chi sum",sum(m['chi']),"chi diff",np.abs(np.array(m['chi'])-x['P'][0]/x['P'][0].sum()).max())
