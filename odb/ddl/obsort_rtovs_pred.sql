//
//-- ODB/SQL file 'obsort_rtovs_pred.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_rtovs_pred AS
  SELECT target, "*@rtovs_pred"
    FROM index, hdr, sat, rtovs, rtovs_pred
   WHERE obstype = $satem
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
