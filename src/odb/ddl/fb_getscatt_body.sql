
//
//-- ODB/SQL file 'fb_getscatt_body.sql'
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

CREATE VIEW fb_getscatt_body AS // Assumes data gathering from one pool at a time
  SELECT bufr, "*@scatt_body"
    FROM hdr, body, sat, scatt, scatt_body
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
     AND (satellite_instrument@hdr   = $satinst   OR $satinst   = -1)
     AND (entryno@body = 1 OR entryno@body = 3)
     AND (( $use_twindow = 0) OR
           ($use_twindow > 0 AND
             twindow(date,time,$refdate,$reftime,$refdt_l,$refdt_r)))
;
