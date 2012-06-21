//
//-- ODB/SQL file 'obsort_ssmi_slev.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_ssmi_slev AS
  SELECT target, "*@ssmi_slev"
    FROM index, hdr, sat, ssmi, ssmi_slev
   WHERE obstype = $satem
     AND obschar.codetype = $ssmi
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
