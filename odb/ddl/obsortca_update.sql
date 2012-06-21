//
//-- ODB/SQL file 'obsortca_update.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsortca_update AS
  SELECT target, "*@update"
  FROM index, hdr, update, body
  WHERE ($all >= 1 OR status.active@hdr = 1)
    AND ($all >= 1 OR status.active@body = 1)
    AND (tslot = 4) AND (obstype NOT IN ($satem,$scatt))
    AND ($all = 2 OR $all = -2 OR obstype IN ($synop,$dribu,$temp,$pilot,$paob)) 
    AND  paral($pe, target)
;
