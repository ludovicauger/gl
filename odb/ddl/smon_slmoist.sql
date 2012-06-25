CREATE VIEW smon_slmoist AS
SELECT
date, time, satid, lat, lon, 
obsvalue,fg_depar, an_depar,
status.active@body, status.passive@body, status.rejected@body, status.blacklisted@body, 
event1.rdb_rejected@body, event1.datum_redundant@body, event1.level_redundant@body,  
event1.duplicate@body, event1.redundant@hdr, anflag.varqc@body, anflag.fg@body
FROM hdr, body, sat
WHERE
codetype@hdr=139 AND varno@body=180 AND fg_depar!=2147483647
;
