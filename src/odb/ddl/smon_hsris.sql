CREATE VIEW smon_hsris AS
SELECT 
satellite_identifier@sat, sensor, date, time, lat, lon, lsm, body.len, solar_zenith@sat, scanpos@radiance,
vertco_reference_1, obsvalue, fg_depar, an_depar, lores@update_1, ctoper@cloud_sink, biascorr, seqno
FROM
hdr, body, sat, radiance, atovs, modsurf, update_1, cloud_sink
WHERE
obstype=7
ORDERBY seqno
;

