//
//-- ODB/SQL file 'obsort_scatt_body.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_scatt_body AS
  SELECT target, "*@scatt_body"
    FROM index, hdr, sat, scatt, scatt_body
   WHERE obstype = $scatt
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
