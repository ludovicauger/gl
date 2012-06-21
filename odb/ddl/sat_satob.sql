//
//-- ODB/SQL file 'sat_satob.sql'
//
//   Last updated:  15-Oct-2001
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sat_satob AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         zenith@satob,            // r/o
         weight[1:43],      // r/o
    FROM index, hdr, sat, satob
   WHERE kset = $kset
     AND obstype = $satob 
;
