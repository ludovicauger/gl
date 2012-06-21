//
//-- ODB/SQL file 'a_ssmi_mlev.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;
SET $hdr_min = 1;
SET $hdr_max = 0;

CREATE VIEW a_ssmi_mlev AS
  SELECT "*@ssmi_mlev"
  FROM   hdr, sat, ssmi, ssmi_mlev
  WHERE	 $hdr_min <= #hdr <= $hdr_max
    AND obstype = $satem 
    AND obschar.codetype = $ssmi
;
