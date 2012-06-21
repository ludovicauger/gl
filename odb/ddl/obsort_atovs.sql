//
//-- ODB/SQL file 'obsort_atovs.sql'
//
//   Last updated:  18-May-2001
//


READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_atovs AS
  SELECT target, "*@atovs"
    FROM index, hdr, sat, atovs
   WHERE obstype = $satem
     AND codetype = $atovs
//   AND obschar.codetype = $atovs
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
