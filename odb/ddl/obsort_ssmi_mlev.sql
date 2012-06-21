//
//-- ODB/SQL file 'obsort_ssmi_mlev.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_ssmi_mlev AS
  SELECT target, "*@ssmi_mlev"
    FROM index, hdr, sat, ssmi, ssmi_mlev
   WHERE obstype = $satem
     AND obschar.codetype = $ssmi
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
