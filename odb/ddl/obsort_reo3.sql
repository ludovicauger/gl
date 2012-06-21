//
//-- ODB/SQL file 'obsort_reo3.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_reo3 AS
  SELECT target, "*@reo3"
    FROM index, hdr, sat, reo3
   WHERE obstype = $satem
     AND (codetype = $reo3)
//   AND (obschar.codetype = $reo3)
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
