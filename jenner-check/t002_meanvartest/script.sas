/* Caller for the meanvartest module defined in
   hxzpython/BayesianNetworks/DiNAToCyto07192022.sas (start meanvartest .. finish;).
   The module body is copied verbatim; only this caller and the two mock
   samples are new. meanvartest first runs an F-test to decide whether the
   two samples have equal variance, then runs the corresponding two-sample
   t-test (Welch or pooled) and returns the mean p-value, the variance
   p-value, and the smaller of the two. */

proc iml;
/* --- meanvartest, copied verbatim from DiNAToCyto07192022.sas --- */
start meanvartest(sample1, sample2, samsize1, samsize2) global(varpvct);
	sampvar1=var(sample1); sampvar2=var(sample2);

	larger=sampvar1<>sampvar2;
	smaller=sampvar1><sampvar2;
	if larger>sampvar2 then do;
		nlarge=samsize1; nsmall=samsize2;
	end;
	else do;
		nlarge=samsize2; nsmall=samsize1;
	end;
	pvar=cdf("F", smaller/larger, nsmall-1, nlarge-1)+sdf("F", larger/smaller, nlarge-1, nsmall-1);

	if (pvar<varpvct) then do; /* two-sample t test without assuming equal variance */
		sumvar=sampvar1/samsize1+sampvar2/samsize2;
		df=sumvar**2/((sampvar1/samsize1)**2/(samsize1-1)+(sampvar2/samsize2)**2/(samsize2-1));
		tstat=(sample1[:]-sample2[:])/sqrt(sumvar);
	end;
	else do; /* two-sample t test assuming equal variance */
		df=samsize1+samsize2-2;
		poolvar=((samsize1-1)*sampvar1+(samsize2-1)*sampvar2)/df;
		tstat=(sample1[:]-sample2[:])/sqrt(poolvar*(1/samsize1+1/samsize2));
	end;
	pmean=2*sdf("T", abs(tstat), df);

	lower=pmean><pvar;

	return(pmean||pvar||lower);
finish;

/* --- caller: two mock samples of node expression-like values --- */
varpvct = &varpvct_level;
sample1 = {2.1, 2.4, 1.9, 2.6, 2.0, 2.3, 2.2, 1.8, 2.5, 2.1};
sample2 = {3.4, 3.1, 3.6, 2.9, 3.3, 3.5, 3.0, 3.2, 3.7, 3.4};

result = meanvartest(sample1, sample2, nrow(sample1), nrow(sample2));
print "Sample 1:", sample1;
print "Sample 2:", sample2;
print "meanvartest result (mean p-value, variance p-value, min p-value):", result;
quit;
