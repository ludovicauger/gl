CREATE VIEW smon_slmoist AS
SELECT
date, time, satellite_identifier@sat, cellno@scatt, lat, lon,
obsvalue,fg_depar, an_depar,
datum_status.active@body, datum_status.passive@body,
datum_status.rejected@body, datum_status.blacklisted@body,
datum_event1.rdb_rejected@body, datum_event1.datum_redundant@body, datum_event1.level_redundant@body,
datum_event1.duplicate@body, report_event1.redundant@hdr, datum_anflag.varqc@body, datum_anflag.fg@body
FROM hdr, body, sat, scatt
WHERE
codetype@hdr=139 AND varno@body=180 AND fg_depar is not NULL
; 
