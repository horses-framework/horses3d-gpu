import re,sys
def lparse(p):
    T=[];X=[];U=[];IT=[];t=0.0;ksp=0;K=[]
    for line in open(p,errors='replace'):
        s=line.split()
        if len(s)==6 and s[0].isdigit() and s[4].isdigit():
            try: t+=float(s[5]); ksp+=int(s[4])
            except: pass
            continue
        if '|' in line:
            v=[x.strip() for x in line.split('|')]
            if len(v)>=8 and v[0].isdigit():
                IT.append(int(v[0]));T.append(t);X.append(float(v[3]));U.append(float(v[7]));K.append(ksp)   # v: it|time|cont|x-mom|y|z|energy|turb
    return T,X,U,IT,K
if __name__=='__main__':
    for d in sys.argv[1:]:
        T,X,U,IT,K=lparse(d+'/run.log'); print(d,len(T),'steps; total wall %.0f s, ksp %d'%(T[-1] if T else 0,K[-1] if K else 0))
        for tt in [600,1200,2400,3600,4800,6000,6900]:
            i=max([k for k in range(len(T)) if T[k]<=tt] or [0])
            print('  t=%5.0f it=%d xm=%.3e tu=%.3e ksp=%d'%(T[i],IT[i],X[i],U[i],K[i]))
