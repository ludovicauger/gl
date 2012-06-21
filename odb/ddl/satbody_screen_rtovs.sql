//
//-- ODB/SQL file 'satbody_screen_rtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satbody_screen_rtovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         radcost,                 // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_body
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
