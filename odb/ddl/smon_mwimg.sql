CREATE VIEW smon_mwimg AS
SELECT  satid, sensor, date, time, lat, lon, predictor_1@atovs_pred, body.len,
        press@body, obsvalue, fg_depar, an_depar, biascorr,
        status.active@body, status.passive@body, status.rejected@body, 
        status.blacklisted@body, event1.rdb_rejected@body, 
        event1.datum_redundant@body, event1.level_redundant@body,  
        event1.duplicate@body, event1.redundant@hdr, anflag.varqc@body, 
        anflag.fg@body, seqno
FROM    hdr, body, sat, atovs, atovs_pred
WHERE   obstype = $satem 
  AND   codetype = $atovs 
  AND   varno = $rawbt 
  AND   sensor IN ($ssmis, $amsre, $tmi)
ORDERBY seqno
;
