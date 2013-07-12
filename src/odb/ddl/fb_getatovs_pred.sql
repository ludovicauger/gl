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
  snow_depth ,     // model snow depth (m)
  surface_class,
  t2m,     // 2m temperature
  albedo,     // albedo
  windspeed10m,     // 10 metre wind speed
  skintemper,
  skintemp[1:$NMXUPD]@radiance,
    FROM hdr, sat, modsurf, radiance
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
     AND (satellite_instrument@sat   = $satinst   OR $satinst   = -1)
     AND (( $use_twindow = 0) OR
           ($use_twindow > 0 AND
             twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r)))
;
