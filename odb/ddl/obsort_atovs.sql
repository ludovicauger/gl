//
//-- ODB/SQL file 'obsort_atovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_atovs AS
  SELECT target, "*@atovs"
    FROM index, hdr, sat, atovs
   WHERE obstype = $satem
     AND obschar.codetype = $atovs
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
