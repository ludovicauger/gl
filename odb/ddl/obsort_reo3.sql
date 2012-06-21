//
//-- ODB/SQL file 'obsort_reo3.sql'
//
//   Last updated:  24-May-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_reo3 AS
  SELECT target, "*@reo3"
    FROM index, hdr, sat, reo3
   WHERE obstype = $satem
     AND (obschar.codetype = $reo3)
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
