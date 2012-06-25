CREATE VIEW scatt_flag AS
SELECT  status.active@body, status.passive@body,
        status.rejected@body,status.blacklisted@body,
        event1.rdb_rejected@body,event1.datum_redundant@body,
        event1.level_redundant@body,event1.duplicate@body,
        event1.redundant@hdr,event1.depar2big@body,anflag.varqc@body,anflag.fg@body,
        event1.vertco_consistency@body,seqno
FROM    hdr, body
WHERE   obstype=9 
  AND   varno IN (124)
ORDERBY seqno
;
