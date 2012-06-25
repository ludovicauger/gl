//
//-- ODB/SQL file 'fb_getatovs_pred.sql'
//
//   Last updated:  17-Feb-2003
//

SET $subtype  = -1;
SET $bufrtype = -1;
SET $satinst   = -1;

SET $use_twindow = 0;
SET $refdate=0; // Reference date (yyyymmdd)
SET $reftime=0; // Reference time (hhmmss)
SET $refdt_l=0; // Left delta margin  (usually : - hh0000/2 + 1 minute)
SET $refdt_r=0; // Right delta margin (usually : + hh0000/2 ... exact)

READONLY;

CREATE VIEW fb_getatovs_pred AS // Assumes data gathering from one pool at a time
  SELECT bufr, 
  lsm,
  orography,
  predictor_3,
  snow_depth ,     // model snow depth (m)
  predictor_5,
  t2m,     // 2m temperature
  albedo,     // albedo
  windspeed10m,     // 10 metre wind speed
  predictor_9,
  predictor_10,
  predictor_11,
  predictor_12,
  predictor_13,
  predictor_14,
  predictor_15,
  predictor_16,
  skintemp_1,
    FROM hdr, sat, atovs, atovs_pred,modsurf
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
     AND (satellite_instrument@hdr   = $satinst   OR $satinst   = -1)
     AND (( $use_twindow = 0) OR
           ($use_twindow > 0 AND
             twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r)))
;
