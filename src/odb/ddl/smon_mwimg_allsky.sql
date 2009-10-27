CREATE VIEW smon_mwimg_allsky AS
SELECT  satid, sensor, date, time, lat, lon, modlsm, body.len,
        press@body, obsvalue, fg_depar, an_depar, biascorr,
        status.active@body, status.passive@body, status.rejected@body,
        status.blacklisted@body, event1.rdb_rejected@body,
        event1.datum_redundant@body, event1.level_redundant@body,
        event1.duplicate@body, event1.redundant@hdr, anflag.varqc@body,
        anflag.fg@body, seqno, tbcloud@hdr
FROM    hdr, body, sat, ssmi, atovs, atovs_pred
WHERE
obstype@hdr=7 AND codetype=215 AND varno@body=119
ORDERBY seqno
;
