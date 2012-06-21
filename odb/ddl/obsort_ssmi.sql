//
//-- ODB/SQL file 'obsort_ssmi.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_ssmi AS
  SELECT target, "*@ssmi"
    FROM index, hdr, sat, ssmi
   WHERE obstype = $satem
     AND obschar.codetype = $ssmi
     AND ($all = 1 OR status.active = 1)
     AND  paral($pe, target)
;
