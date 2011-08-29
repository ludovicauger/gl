//
//-- ODB/SQL file 'poolmask_3.sql'
//
//   Last updated:  05-Mar-2003
//

SET $subtype  = -1;
SET $bufrtype = -1;
SET $satinst  = -1;

READONLY;

CREATE VIEW poolmask_3 AS
  SELECT DISTINCT poolno
    FROM poolmask
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
     AND (satellite_instrument  = $satinst  OR $satinst  = -1)
;
