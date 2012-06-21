//
//-- ODB/SQL file 'obsort_update_1.sql'
//
//   Last updated:  29-Aug-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_update_1 AS
  SELECT target, "*@update[1]"
    FROM index, hdr, update[1], body
   WHERE ($all = 1 OR status.active@hdr = 1)
     AND ($all = 1 OR status.active@body = 1)
     AND  paral($pe, target)
;
