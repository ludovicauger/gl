CREATE VIEW amv_flag2 AS
SELECT  status.active@body, status.passive@body,
        status.rejected@body,status.blacklisted@body,
        event1.rdb_rejected@body,event1.datum_redundant@body,
        event1.level_redundant@body,event1.duplicate@body,
        event1.redundant@hdr,anflag.varqc@body,anflag.fg@body,
        event1.vertco_consistency@body,seqno
FROM    hdr, body
WHERE   obstype=$satob 
  AND   varno IN ($u)
ORDERBY seqno
;
