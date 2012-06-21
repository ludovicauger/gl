//
//-- ODB/SQL file 'obsort_atovs_pred.sql'
//
//   Last updated:  18-May-2001
//


READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_atovs_pred AS
  SELECT target, "*@atovs_pred"
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE obstype = $satem
     AND codetype = $atovs
//   AND obschar.codetype = $atovs
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
