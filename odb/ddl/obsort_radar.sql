//
//-- ODB/SQL file 'obsort_radar.sql'
//
//   Last updated:  20-Dec-2005
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_radar AS
  SELECT target, "*@radar"
    FROM index, hdr, sat, radar
   WHERE obstype = $radar
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
