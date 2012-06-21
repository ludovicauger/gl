//
//-- ODB/SQL file 'satbody_screen_ssmi.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW satbody_screen_ssmi AS
  SELECT seqno  READONLY,               // r/o; MUST BECOME FIRST
         depar,                   // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_body
   WHERE kset = $kset
     AND obstype = $satem
     AND obschar.codetype = $ssmi
;
