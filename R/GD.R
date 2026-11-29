GD=function(X=NULL,y=NULL,XX=NULL,Xy=NULL,...)
{
	out=NULL

	if(!is.null(X) & !is.null(y))
	{
		out=GD.data(X,y,...)			
	}else{
	   if(!is.null(XX) & !is.null(Xy))
	   {
		out=GD.SS(XX, Xy,...)
	   }
	}

	return(out)
}
