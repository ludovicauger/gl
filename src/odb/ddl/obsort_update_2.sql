//
//-- ODB/SQL file 'obsort_update_2.sql'
//
//   Last updated:  21-Aug-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_update_2 AS
  SELECT target READONLY, "*@update_2"
    FROM index, hdr, update[2], body
   WHERE ( ($all = 1)
         OR ($all = 0 AND status.active@hdr = 1 AND status.active@body = 1)
         OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
