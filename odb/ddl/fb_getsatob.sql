//
//-- ODB/SQL file 'fb_getsatob.sql'
//
//   Last updated:  15-Oct-2001
//

SET $subtype  = -1;
SET $bufrtype = -1;
SET $satinst   = -1;

READONLY;

CREATE VIEW fb_getsatob AS // Assumes data gathering from one pool at a time
  SELECT bufr,"*@hdr", "*@satob"
    FROM hdr, sat, satob
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
     AND (satinst   = $satinst   OR $satinst   = -1)
;
