//
//-- ODB/SQL file 'obsort_ssmi_body.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_ssmi_body AS
  SELECT target, "*@ssmi_body"
    FROM index, hdr, sat, ssmi, ssmi_body
   WHERE obstype = $satem
     AND codetype = $ssmi
//   AND obschar.codetype = $ssmi
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
