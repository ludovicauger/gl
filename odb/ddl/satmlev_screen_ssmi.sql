//
//-- ODB/SQL file 'satmlev_screen_ssmi.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satmlev_screen_ssmi AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         clw[$BG],clw[$ADJ],      // possibly updated
         q[$BG],q[$ADJ],          // possibly updated
         press,temp[$BG],         // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_mlev
   WHERE kset = $kset
     AND obstype = $satem 
     AND obschar.codetype = $ssmi
;
