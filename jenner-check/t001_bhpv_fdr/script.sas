/* Caller for the BHpv module (Benjamini-Hochberg FDR procedure) defined in
   hxzpython/BayesianNetworks/DiNAToCyto07192022.sas (start BHpv .. finish;).
   The module body is copied verbatim; only this caller and the mock p-value
   vector are new. BHpv takes a vector of raw p-values and the global fdr
   threshold, and returns the indices of the p-values that survive the
   Benjamini-Hochberg step-up procedure at level fdr (or -1 if none do). */

proc iml;
/* --- BHpv, copied verbatim from DiNAToCyto07192022.sas --- */
start BHpv(pvs) global(fdr);
	m=max(nrow(pvs),ncol(pvs));
	ids=do(1, m, 1)`;
	tag=ids||pvs;
	call sort(tag, 2);
	crt=fdr*(ids/m); /* this is the BH critical value for each sorted pvalue */
	lower=loc(tag[, 2]<crt);
	if ncol(lower)>0 then do;
		cutoff=lower[ncol(lower)];
		claim=tag[, 1][1:cutoff];
		return(claim);
	end;
	else do;
		return(-1); /* this means no significant pvalues */
	end;
finish;

/* --- caller: 10 mock node-test p-values, mix of small and large --- */
fdr=&fdr_level;
pvs={0.001, 0.004, 0.019, 0.021, 0.045, 0.081, 0.130, 0.240, 0.410, 0.720};

significant = BHpv(pvs);
print "Input p-values:", pvs;
print "FDR level:" fdr;
print "BH-significant node indices:", significant;
quit;
