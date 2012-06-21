//
//-- ODB/SQL file 'sat_rtovs_mlev.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sat_rtovs_mlev AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         temp[$ADJ],              // r/o
    FROM index, hdr, sat, rtovs, rtovs_mlev
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
