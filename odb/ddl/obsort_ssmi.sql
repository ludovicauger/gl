//
//-- ODB/SQL file 'obsort_ssmi.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_ssmi AS
  SELECT target, "*@ssmi"
    FROM index, hdr, sat, ssmi
   WHERE obstype = $satem
     AND codetype = $ssmi
//   AND obschar.codetype = $ssmi
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
