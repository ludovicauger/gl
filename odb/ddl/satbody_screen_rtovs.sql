//
//-- ODB/SQL file 'satbody_screen_rtovs.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW satbody_screen_rtovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         radcost,                 // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_body
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
