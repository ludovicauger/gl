//
//-- ODB/SQL file 'obsort_sat.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_sat AS
  SELECT target, "*@sat"
    FROM index, hdr, sat
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  sat.len == 1
     AND  paral($pe, target)
;
