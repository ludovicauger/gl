//
//-- ODB/SQL file 'obsort_rtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_rtovs AS
  SELECT target, "*@rtovs"
    FROM index, hdr, sat, rtovs
   WHERE obstype = $satem
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
