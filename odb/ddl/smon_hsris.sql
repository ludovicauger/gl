CREATE VIEW smon_hsris AS
SELECT 
satid, sensor, date, time, lat, lon, predictor_1@atovs_pred, body.len, solar_zenith@atovs, fov,
press, obsvalue, fg_depar, an_depar, lores@update_1, biascorr, seqno
FROM
hdr, body, sat, atovs, atovs_pred, update_1
WHERE
obstype=7
ORDERBY seqno
;

