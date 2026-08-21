/* Caller for the quality module defined in
   hxzpython/BayesianNetworks/ROC08082023.sas (start quality .. finish;).
   The module body is copied verbatim; only this caller and the two mock
   5-node graphs (an estimated graph and a "true" graph) are new. quality
   compares an estimated graph against a known true graph and returns four
   metrics: true positive rate (tpr), false discovery rate (fdr),
   specificity (specif), and an overall correctness rate (corre) — the
   metrics the repo's own simulation study uses to score how well its
   graph-estimation methods recover a known network structure. */

proc iml;
/* --- quality, copied verbatim from ROC08082023.sas --- */
start quality(graphest, truegraph);
	wanttotal=ncol(loc(truegraph^=0));
	pall=ncol(truegraph);
	allpossible=pall*(pall-1)/2;
	allneg=allpossible-wanttotal;

	predicted=sum(graphest^=0);	/* number of edges in the estimated graph */
	if predicted=0 then do; /* this means the estimated graph is empty */
		expected=0; reversed=0;
	end;
	else do;
		expected=sum(truegraph[loc(graphest^=0)]^=0);
		reversed=sum(truegraph`[loc(graphest^=0)]^=0);
	end;
	expected=sum(truegraph[loc(graphest^=0)]^=0); /* among the edges in the estimated graph, how many are also in the true graph */
	reversed=sum(truegraph`[loc(graphest^=0)]^=0); /* among the edges in the estimated graph, how many are reversed in the true graph */
	fp=predicted-expected-reversed; /* among the edges in the estimated graph, how many are absence in the true graph regardless of the direction */
	missing=sum((graphest[loc(truegraph^=0)]=0)#(graphest`[loc(truegraph^=0)]=0)); /* number of edges in the true graph that are missing in the estimated graph regardless of the direction */
	tpr=expected/wanttotal; /* true positive rate */
	if predicted=0 then fdr=0;
	else fdr=(reversed+fp)/predicted; /* false discovery rate */
	specif=(sum(graphest[loc(truegraph=0)]=0)-pall)/(sum(truegraph=0)-pall); /* among the zero off diag spots in the true B matrix, the proportion of spots that are also zero in the estimated B */
	corre=(expected+allneg*specif)/allpossible;  /* correctness rate */

	assess=tpr||fdr||specif||corre;
	return(assess);
finish;

/* --- caller: a mock 5-node true graph and a mock estimated graph with one
       missed edge, one reversed edge, and one false positive --- */
truegraph = { 0    0.8  0    0    0,
              0    0    0.6  0    0,
              0    0    0    0.5  0,
              0    0    0    0    0,
              0    0    0    0    0 };

/* estimated: correctly finds 1->2; reverses 2->3 as 3->2; misses 3->4;
   adds a spurious 1->5 */
graphest =  { 0    0.7  0    0    0.4,
              0    0    0    0    0,
              0    0.5  0    0    0,
              0    0    0    0    0,
              0    0    0    0    0 };

assess = quality(graphest, truegraph);
print "True graph:", truegraph;
print "Estimated graph:", graphest;
print "Quality metrics (tpr, fdr, specificity, correctness):", assess;
quit;
