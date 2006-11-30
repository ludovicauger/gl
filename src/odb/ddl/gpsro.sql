CREATE VIEW gpsro AS
SELECT 
lat, lon, body.len, time, date, 
press, obsvalue, fg_depar, an_depar, seqno
FROM
hdr, body, sat
WHERE
obstype=$limb
ORDERBY seqno
;

