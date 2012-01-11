//
//-- ODB/SQL file 'fb_gettypes.sql'
//
//   Last updated:  17-Feb-2003
//

READONLY;

SET $use_twindow = 0;
SET $refdate=0; // Reference date (yyyymmdd)
SET $reftime=0; // Reference time (hhmmss)
SET $refdt_l=0; // Left delta margin  (usually : - hh0000/2 + 1 minute)
SET $refdt_r=0; // Right delta margin (usually : + hh0000/2 ... exact)

CREATE VIEW fb_gettypes_sat AS
  SELECT DISTINCT subtype, bufrtype, satellite_instrument
    FROM hdr, sat
   WHERE ( $use_twindow = 0) OR
          ( $use_twindow > 0 AND
            twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r))
    AND sat.len > 0
;
