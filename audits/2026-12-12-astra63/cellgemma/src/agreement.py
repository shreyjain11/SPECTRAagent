"""Exploratory arithmetic decomposition of unbalanced split-half direction accuracy."""
from recheck import *
def estimate(k,save=False):
    f=pd.read_csv(D/f'{k}-features.csv.gz')
    s=np.load(R/f'{k}_direction.npz')
    y1,y2=s['halves']
    pred=s['model']
    def decompose(j):
        z=f.level5.to_numpy()==j
        # The margin above chance averaged over the two truth halves
        # is zero for discordant, nonzero signs. Keep the tie remainder.
        u=y1[:,z]
        v=y2[:,z]
        m=pred[:,z]*(u+v)/4
        agree=(u==v)&(u!=0)
        q=agree.mean(axis=1)
        c=(m*agree).sum(axis=1)/agree.sum(axis=1)
        ties=(m*((u==0)|(v==0))).mean(axis=1)
        np.testing.assert_allclose(m.mean(1),q*c+ties,atol=1e-13)
        return m.mean(1),q,c,ties
    N,x,y,u=decompose(1)
    F,a,b,v=decompose(5)
    values={'mean_half_gap':N-F,'agreement_frequency':(x-a)*(y+b)*.5,
            'within_agreement':(x+a)*(y-b)*.5,'truth_ties':u-v}
    np.testing.assert_allclose(values['mean_half_gap'],sum(list(values.values())[1:]),atol=1e-14)
    if save:pd.DataFrame({'case':s['cases'],**values}).to_csv(R/f'{k}_agreement.csv',index=False)
    return pd.DataFrame([dict(panel=k,term=t,mean=interval(z)[0],lower=interval(z)[1],upper=interval(z)[2])
                         for t,z in values.items()])
if __name__=='__main__':
    frame=pd.concat([estimate(k,True) for k in ['A','B']])
    frame.to_csv(R/'agreement.csv',index=False)
    print(frame.round(6).to_string(index=False))
