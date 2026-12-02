GD.CV=function(X,y,nTst=round(nrow(X)*0.2),
                   scaleX=FALSE,centerX=TRUE,
                   learningRate=1/30,nRep=10,nIter=100,
                   b=NULL,useSS=FALSE,
                   seed=sample(1000:30000,1),...){

    set.seed(seed)
    n=nrow(X)
    p=ncol(X)
    nTrn=n-nTst
    if(is.null(b)){
        b=rep(0,p)
        names(b)=colnames(X)
    }

    COR=matrix(nrow=nRep,ncol=nIter)

    for(i in 1:nRep){
        tst=sample(1:n,size=nTst)
        trn=(1:n)[-tst]
        XTRN=X[trn,,drop=FALSE]

        if(useSS){

	    #B=GDXy(X=XTRN,y=y[trn],centerX=centerX,scaleX=scaleX,nIter=nIter,
            #       b=b,learningRate=learningRate,returnPath=TRUE,...)

	    XTRN=scale(XTRN, center=centerX, scale=scaleX)
            yTRN=scale(y[trn], center=TRUE)
            XTRNXTRN=crossprod(XTRN)
            XTRNyTRN=crossprod(XTRN,yTRN)
            B=GD.SS(XX=XTRNXTRN,Xy=XTRNyTRN,nIter=nIter, 
                    b=b,learningRate=learningRate,returnPath=TRUE,...)

        }else{
            #B=GDXy2(X=XTRN,y=y[trn],centerX=centerX,scaleX=scaleX,nIter=nIter,
            #        b=b,learningRate=learningRate,returnPath=TRUE,...)
            B=GD.data(X=XTRN,y=y[trn],centerX=centerX,scaleX=scaleX,nIter=nIter,
                    b=b,learningRate=learningRate,returnPath=TRUE,...)
        }

        XTST=X[tst,,drop=FALSE]
        yTST=y[tst]
        if(scaleX){ # use training SDs; centering is irrelevant for correlation
            sdTrn=apply(XTRN,2,sd) #scaling with training SDs
            sdTrn[sdTrn==0]=1
            XTST=sweep(XTST,2,sdTrn,"/")
        }

        YHat=XTST%*%B
        COR[i,]=apply(YHat,2,cor,y=yTST)
    }

	COR=data.frame(nIter=1:nIter,
                   Cor=colMeans(COR,na.rm=TRUE),
                   SD=apply(COR,2,sd,na.rm=TRUE))

    # optimal stopping scales ~linearly with training sample size
    suggestedES=ceiling(which.max(COR$Cor)*n/nTrn)

    #if(suggestedES>nIter){warning("The optimal early stopping may be higher than the maximun number of cycles (nIter) run.") }

    #return(list(suggestedES=suggestedES,usedSS=useSS,COR=COR,seed=seed))
    return(COR)
}
