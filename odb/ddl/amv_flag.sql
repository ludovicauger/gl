SET $refdt_l=0;
SET $refdt_r=0;
SET $refdate=0;
SET $reftime=0;
SET $zatid  =-1;
SET $zenzor =-1;

CREATE VIEW amv_flag AS
SELECT  status.active@body, status.passive@body,
        status.rejected@body,status.blacklisted@body,
        event1.rdb_rejected@body,event1.datum_redundant@body,
        event1.level_redundant@body,event1.duplicate@body,
        event1.redundant@hdr,anflag.varqc@body,anflag.fg@body,
        event1.vertco_consistency@body,seqno
FROM    hdr, body, sat, satob
WHERE   obstype=$satob 
  AND   satid = $zatid 
  AND   comp_method = $zenzor
  AND   twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r)
  AND   varno IN ($u)
ORDERBY seqno
;
