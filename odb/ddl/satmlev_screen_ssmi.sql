//
//-- ODB/SQL file 'satmlev_screen_ssmi.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW satmlev_screen_ssmi AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         clw[$BG],clw[$ADJ],      // possibly updated
         q[$BG],q[$ADJ],          // possibly updated
         press,temp[$BG],         // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_mlev
   WHERE kset = $kset
     AND obstype = $satem 
     AND obschar.codetype = $ssmi
;
