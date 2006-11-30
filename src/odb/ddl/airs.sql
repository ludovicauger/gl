CREATE VIEW airs AS
SELECT 
lat, lon, body.len,
solar_zenith@atovs, fov, time, predictor_1@atovs_pred, date, 
press, obsvalue, fg_depar, an_depar, lores@update_1,
biascorr, seqno
FROM
hdr, body, sat, atovs, atovs_pred, update_1
WHERE
obstype=7 AND satid=784
ORDERBY seqno
;

