/* Caller for the getpv2 module defined in
   hxzpython/BayesianNetworks/DiNAToCyto07192022.sas (start getpv2 .. finish;).
   The module body is copied verbatim; only this caller and the mock 4-node
   dataset are new. getpv2 takes an estimated graph (which columns/rows are
   nonzero parent edges), the underlying data, and a row-selection indicator
   ("mark"), and returns a p-value matrix for the unpenalized OLS refit of
   each node's regression on its selected parents, using a sandwich
   (heteroskedasticity-robust) variance estimator. This is the module the
   repo's own findgraph2-based pipeline calls right after estimating a
   graph's structure, to attach significance to each retained edge. */

proc iml;
/* --- getpv2, copied verbatim from DiNAToCyto07192022.sas --- */
start getpv2(graphest, allw, mark) global(n, y, w, d);
	pall=ncol(allw); totn=nrow(allw);
	pvmat=j(pall, pall, -8);
	do j=1 to pall;
		whichcol=loc(graphest[, j]^=0); d=ncol(whichcol);
		if (d>0) then do;
			whichrow=loc(mark[, j]=1);
			nall=sum(mark[,j]);

			/*~~~~~~~~~~~~ center but not standardize w and y ~~~~~~~~~~~~*/
			yw=allw[whichrow, j]||allw[whichrow, whichcol];
			yw=yw-yw[:,];
			y=yw[, 1]; w=yw[, 2:(d+1)];

			Bhat=inv(w`*w)*w`*y;

			meatmat=0; breadmat=0;
			do i=1 to nall;
			    score=w[i, ]`*(y[i]-w[i,]*Bhat);
				hess=-w[i,]`*w[i,];
			    meatmat=meatmat+score*score`;
				breadmat=breadmat+hess;
			end;
			meatmat=meatmat/nall; breadmat=breadmat/nall;
			ainv=ginv(breadmat);

			varbhat=ainv*meatmat*ainv`/nall;
			tval=Bhat/sqrt(vecdiag(varbhat));
			pvmat[whichcol, j]=2*CDF('T', -abs(tval), nall-d);
		end;
	end;
	return(pvmat);
finish;

/* --- caller: a mock 4-node, 40-observation dataset with a known graph --- */
call randseed(20230815);
n = 40;
x1 = j(n, 1, 0); call randgen(x1, "Normal", 0, 1);
x2 = j(n, 1, 0); call randgen(x2, "Normal", 0, 0.6); x2 = 0.9*x1 + x2;
x3 = j(n, 1, 0); call randgen(x3, "Normal", 0, 0.6); x3 = 0.7*x1 - 0.4*x2 + x3;
x4 = j(n, 1, 0); call randgen(x4, "Normal", 0, 1);
allw = x1 || x2 || x3 || x4;

/* estimated graph: node 1 -> node 2, nodes 1 & 2 -> node 3, node 4 isolated */
graphest = { 0  1  1  0,
             0  0  1  0,
             0  0  0  0,
             0  0  0  0 };

/* every observation applies to every node's regression */
mark = j(n, 4, 1);

pvmat = getpv2(graphest, allw, mark);
print "Estimated graph (columns = children, nonzero = edge from row to column):", graphest;
print "p-value matrix for each retained edge (only nonzero-graph entries are meaningful):", pvmat;
quit;
