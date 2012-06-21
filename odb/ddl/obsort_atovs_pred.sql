//
//-- ODB/SQL file 'obsort_atovs_pred.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_atovs_pred AS
  SELECT target, "*@atovs_pred"
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE obstype = $satem
     AND obschar.codetype = $atovs
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
