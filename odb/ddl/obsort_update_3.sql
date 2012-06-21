//
//-- ODB/SQL file 'obsort_update_3.sql'
//
//   Last updated:  26-Mar-2002
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_update_3 AS
  SELECT target READONLY, "*@update_3"
    FROM index, hdr, update[3], body
   WHERE ($all = 1 OR status.active@hdr = 1)
     AND ($all = 1 OR status.active@body = 1)
     AND  paral($pe, target)
;
