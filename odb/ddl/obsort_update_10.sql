//
//-- ODB/SQL file 'obsort_update_10.sql'
//
//   Last updated:  26-Mar-2002
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_update_10 AS
  SELECT target READONLY, "*@update_10"
    FROM index, hdr, update[10], body
   WHERE ( ($all = 1)
         OR ($all = 0 AND status.active@hdr = 1 AND status.active@body = 1)
         OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
