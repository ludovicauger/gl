//
//-- ODB/SQL file 'satmlev_screen_rtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satmlev_screen_rtovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         ozone[$BG],ozone[$ADJ],         // possibly updated
         press,q[$BG],q[$ADJ],           // possibly updated
         temp[$BG],temp[$ADJ],           // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_mlev
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
