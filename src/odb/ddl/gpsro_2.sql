CREATE VIEW gpsro_2 AS
SELECT
date, time, satid, lat, lon, retrtype, radcurv,
press@body, obsvalue, fg_depar, an_depar, final_obs_error, biascorr,
status.active@body, status.passive@body, status.rejected@body, status.blacklisted@body, event1.rdb_rejected@body, event1.datum_redundant@body, event1.level_redundant@body,  event1.duplicate@body, event1.redundant@hdr, anflag.varqc@body, anflag.fg@body, seqno
FROM
index, hdr, body, errstat, sat, atovs
WHERE
obsvalue is not NULL
ORDERBY seqno
;
