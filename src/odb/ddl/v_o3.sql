// aux1@body is now aux[1]@body i.e. aux_1@body [23/1/04 SS]
// FROM * is not valide anymore; we now have new tables for enda 
// which contain an_depar, fg_depar, etc. [23/02/10 AF]

READONLY;

SET $reflat = 60;
SET $reflon = 0;
SET $refdist = 5000;
SET $refdate = 20021101;
SET $reftime = 030000;
SET $refdt_l = 1;
SET $refdt_r = 5;

CREATE VIEW v_o3 AS
SELECT date@hdr, time@hdr, lat@hdr, lon@hdr, satellite_identifier@sat, instrument_type@reo3, 
       vertco_reference_1@body, vertco_reference_2@body, aux_1@body, number_layers@reo3,
       obsvalue@body, fg_depar, an_depar
//FROM   hdr, body, sat, reo3, update  // ok for <= 25r1
FROM   hdr, body, sat, reo3  // ok for >= 25r3
// AF FROM   *
 WHERE obstype@hdr = $satem AND varno = 206
   AND satellite_identifier@sat IN ( 207 )
   AND dist($reflat, $reflon, $refdist, rad2deg(lat@hdr), rad2deg(lon@hdr))
   AND twindow(date,time@hdr,$refdate,$reftime,$refdt_l,$refdt_r)
;
