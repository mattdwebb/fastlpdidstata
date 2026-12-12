version 16

mata:
real scalar _flp_prepared_version() {
    return(1)
}
void _flp_cached(string scalar pn,string scalar cn,string scalar an,string scalar un,
    real scalar reweighted,real scalar native,string scalar out)
{
    real matrix P,X,FE,B,X0
    real colvector groups,gr,a,use,ix,keep,cohort,y,d,t,c,w,times,clusters,b,r,s,cs,ok
    real rowvector m
    real scalar i,j,K,N,G,nt,n,ra,est,se,correction
    P=st_matrix(pn); gr=st_data(.,cn); a=st_data(.,an); use=st_data(.,un)
    groups=uniqrows(sort(select(gr,use),1)); keep=J(rows(P),1,0); cohort=J(rows(P),1,.)
    for(i=1;i<=rows(groups);i++) {
        ix=selectindex(use:&(gr:==groups[i]))
        if(rows(ix)!=sum(P[,1]:==groups[i]) | min(a[ix])!=max(a[ix])) _error(198)
        ix=selectindex(P[,1]:==groups[i]); keep[ix]=J(rows(ix),1,1)
        cohort[ix]=J(rows(ix),1,mean(select(a,use:&(gr:==groups[i]))))
    }
    d=(cohort:>0):&(P[,2]:==cohort)
    ok=keep:&(P[,3]:<.):&(P[,5]:<.):&(d:|((P[,4]:<.):&((cohort:==0):|(cohort:>P[,4]))))
    if(cols(P)>5) ok=ok:&(!rowmissing(P[,6..cols(P)]))
    t=P[,2]; w=J(rows(P),1,1); times=uniqrows(sort(select(t,ok),1))
    ra=reweighted & cols(P)>5
    for(j=1;j<=rows(times);j++) {
        ix=selectindex(ok:&(t:==times[j])); n=rows(ix); nt=sum(d[ix])
        if(reweighted & (nt==n | (!ra & !nt)) | (!reweighted & n<=1)) ok[ix]=J(n,1,0)
        else if(reweighted & !ra) w[ix]=J(n,1,n/(n-nt))
    }
    ix=selectindex(ok); y=P[ix,5]; d=d[ix]; t=t[ix]; c=P[ix,1]; w=w[ix]; N=rows(ix)
    st_matrix(out,J(1,4,.))
    if(!N | !sum(d) | !sum(1:-d)) return
    times=uniqrows(sort(t,1)); clusters=uniqrows(sort(c,1)); G=rows(clusters)
    FE=J(N,rows(times),0)
    for(j=1;j<=rows(times);j++) FE[,j]=(t:==times[j])
    X=FE
    if(cols(P)>5) X=X,P[ix,6..cols(P)]
    if(ra) {
        ix=selectindex(d:==0); X0=X[ix,]
        if(rank(X0)<cols(X0)) return
        B=invsym(cross(X0,X0)); b=B*cross(X0,y[ix])
        r=y-X*b; ix=selectindex(d:==1); est=mean(r[ix]); m=mean(X[ix,])
        if(native) s=(d:*(r:-est)-(1:-d):*r:*(X*B*m')*sum(d))/sum(d)
        correction=1
    }
    else {
        X=d,X; K=cols(X)
        if(rank(X)<K) return
        B=invsym(cross(X,w,X)); b=B*cross(X,w,y); est=b[1]
        if(native) s=(X*B[,1]):*w:*(y-X*b)
        correction=G/(G-1)*(N-1)/(N-K)
    }
    se=.
    if(native) {
        cs=J(G,1,0)
        for(j=1;j<=G;j++) cs[j]=sum(select(s,c:==clusters[j]))
        se=sqrt(correction*cross(cs,cs))
    }
    st_matrix(out,(est,se,N,G))
}
end
