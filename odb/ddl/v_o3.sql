// aux1@body is now aux[1]@body i.e. aux_1@body [23/1/04 SS]

READONLY;

SET $reflat = 60;
SET $reflon = 0;
SET $refdist = 5000;
SET $refdate = 20021101;
SET $reftime = 030000;
SET $refdt_l = 1;
SET $refdt_r = 5;

CREATE VIEW v_o3 AS
SELECT date@hdr, time@hdr, lat@hdr, lon@hdr, satid@sat, instrument_type@reo3, 
       press@body, press_rl@body, aux_1@body, number_layers@reo3,
       obsvalue@body, fg_depar, an_depar
//FROM   hdr, body, sat, reo3, update  // ok for <= 25r1
//FROM   hdr, body, sat, reo3  // ok for >= 25r3
FROM   *
 WHERE obstype@hdr = $satem AND varno = 206
   AND satid IN ( 207 )
   AND dist($reflat, $reflon, $refdist, rad2deg(lat@hdr), rad2deg(lon@hdr))
   AND twindow(date,time@hdr,$refdate,$reftime,$refdt_l,$refdt_r)
;
