//
//-- ODB/SQL file 'satbody_screen_ssmi.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satbody_screen_ssmi AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         depar,                   // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_body
   WHERE kset = $kset
     AND obstype = $satem
     AND obschar.codetype = $ssmi
;
