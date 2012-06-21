CREATE VIEW tcwv AS
SELECT
date, time,
satid,
lat, lon,
typesurf,
obsvalue, fg_depar, an_depar, biascorr,
failure_1dvar, iterno_conv_1dvar,
status.active@body, status.passive@body, status.rejected@body, status.blacklisted@body, event1.rdb_rejected@body, event1.datum_redundant@body, event1.level_redundant@body,  event1.duplicate@body, event1.redundant@hdr, anflag.varqc@body, anflag.fg@body
FROM
hdr, body, sat, ssmi
WHERE
obstype@hdr=7 AND satid=244 AND codetype=215 AND varno@body=9 AND failure_1dvar>=0
;
