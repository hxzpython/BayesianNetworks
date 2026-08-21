/* Caller for the FindDriver module defined in
   hxzpython/BayesianNetworks/DiNAToCyto07192022.sas (start FindDriver .. finish;).
   The module body is copied verbatim; only this caller and the two mock
   5-node parent matrices (bigBnow1, bigBnow2) are new. FindDriver takes a
   list of "differential" node indices and, for each, compares its parent
   set under graph 1 vs graph 2: any parent present in one graph but not the
   other is flagged as a driver node. */

proc iml;
/* --- FindDriver, copied verbatim from DiNAToCyto07192022.sas --- */
start FindDriver(DiffNode) global(pall, bigBnow1, bigBnow2);
	tophowmany=max(nrow(DiffNode), ncol(DiffNode));
	driver=j(tophowmany, pall, 0);
	do k=1 to tophowmany;
		child=DiffNode[k];
		pa1=loc(bigBnow1[, child]^=0);
		pa2=loc(bigBnow2[, child]^=0);
		nopa1=ncol(pa1); nopa2=ncol(pa2);

		if ((nopa1><nopa2)>0) then do;
			discrep=setdif(union(pa1, pa2), xsect(pa1, pa2)); /* the symmetric difference between two parent sets */
			if ncol(discrep)>0 then driver[k, discrep]=1;
		end;
		else do;
			if (nopa1=0 & nopa2>0) then driver[k, pa2]=1;
			if (nopa2=0 & nopa1>0) then driver[k, pa1]=1;
		end;
	end;
	touched=loc(driver[+, ]>0);
	claimdriv=ncol(touched);
	if claimdriv>0 then return(touched);
	else return(-1);
finish;

/* --- caller: two mock 5-node graphs (columns = children, rows = parents) --- */
pall = 5;
bigBnow1 = { 0     0.4   0     0     0,
             0     0     0.7   0     0,
             0.5   0     0     0     0,
             0     0.3   0     0     0,
             0     0     0     0.6   0 };

bigBnow2 = { 0     0.4   0.2   0     0,
             0     0     0.7   0     0,
             0.5   0     0     0     0,
             0     0     0     0     0,
             0     0     0     0.6   0 };

diffnode = {2, 4}; /* nodes 2 and 4 flagged as differentially connected upstream */
drivers = FindDriver(diffnode);
print "Graph 1 parent matrix:", bigBnow1;
print "Graph 2 parent matrix:", bigBnow2;
print "Differential nodes tested:", diffnode;
print "Driver nodes (parents that differ between graph 1 and graph 2):", drivers;
quit;
