//
//-- ODB/SQL file 'obsort_scatt.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_scatt AS
  SELECT target, "*@scatt"
    FROM index, hdr, sat, scatt
   WHERE obstype = $scatt
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
