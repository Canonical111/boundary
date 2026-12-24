from campaign import *
def brief(Q,n=5):
    for q in Q[:n]:
        u=q['v'][:q['n']]
        print(q['id'],q['n'],q['K'],str(q.get('typ',''))[:3],np.round(u[:2]+sorted(u[2:])[:3],5),*[f"{q[i]:.2g}" for i in ['train','higher','maxC']])
def eligible(q):
    h=q['v'][:q['n']]
    return min(h)>.010 and q['maxC']<60 and q['train']<.1 and min(abs(np.subtract.outer(h,h)+np.eye(len(h))).ravel())>1e-4
def rank(q):
    return q['train']+.11*q['higher']
if __name__=='__main__':
    Q=loadset('calibration/joint')
    for b in ['light','gap']:
        for ty in ['color','real','complex']:
            s=[q for q in Q if q['batch']==b and q['typ']==ty and eligible(q)]
            print(b,ty,len(s))
            brief(sorted(s,key=rank),5)
    print('top large gap')
    brief(sorted((q for q in Q if min(q['v'][:q['n']])>2.42 and eligible(q)),key=rank),10)
