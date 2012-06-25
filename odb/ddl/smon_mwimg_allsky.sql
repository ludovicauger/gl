CREATE VIEW smon_mwimg_allsky AS
SELECT  satellite_identifier@sat, sensor, date,
        time, lat, lon, lsm, body.len,
        vertco_reference_1@body, obsvalue,
        fg_depar, an_depar, biascorr,
        datum_status.active@body, datum_status.passive@body,
        datum_status.rejected@body,
        datum_status.blacklisted@body,
        datum_event1.rdb_rejected@body,
        datum_event1.datum_redundant@body,
        datum_event1.level_redundant@body,
        datum_event1.duplicate@body,
        report_event1.redundant@hdr, datum_anflag.varqc@body,
        datum_anflag.fg@body,
        seqno, report_tbcloud

FROM    hdr, body, sat, modsurf, allsky
WHERE
obstype@hdr=7 AND codetype=215 AND varno@body=119
ORDERBY seqno
;