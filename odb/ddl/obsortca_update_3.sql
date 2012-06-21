//
//-- ODB/SQL file 'obsortca_update_3.sql'
//
//   Last updated:  26-Mar-2002
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsortca_update_3 AS
  SELECT target, "*@update[3]"
    FROM index, hdr, update[3], body
   WHERE ($all = 1 OR status.active@hdr = 1)
     AND ($all = 1 OR status.active@body = 1)
      AND (obstype IN ($synop,$dribu,$temp,$pilot,$paob) ) AND (tslot = 4)
     AND  paral($pe, target)
;
