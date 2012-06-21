//
//-- ODB/SQL file 'satbody_tovsrtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;


CREATE VIEW satbody_tovsrtovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         radcost,                 // possibly updated
         depar,                   // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_body
   WHERE obstype = $satem
     AND (obschar.codetype = $tovs OR obschar.codetype = $rtovs)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
