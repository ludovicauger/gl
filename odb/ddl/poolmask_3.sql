//
//-- ODB/SQL file 'poolmask_3.sql'
//
//   Last updated:  15-Oct-2001
//

SET $subtype  = -1;
SET $bufrtype = -1;

READONLY;

CREATE VIEW poolmask_3 AS
  SELECT DISTINCT poolno
    FROM poolmask
   WHERE (subtype  = $subtype  OR $subtype  = -1)
     AND (bufrtype = $bufrtype OR $bufrtype = -1)
;
