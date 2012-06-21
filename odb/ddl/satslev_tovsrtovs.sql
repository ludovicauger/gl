//
//-- ODB/SQL file 'satslev_tovsrtovs.sql'
//
//   Last updated:  01-Feb-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satslev_tovsrtovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         surfpress[$BG],          // possibly updated
         surfpress[$ADJ],         // possibly updated
         skintemp[$BG],           // possibly updated
         skintemp[$ADJ],          // possibly updated
         t2m[$BG],t2m[$ADJ],      // possibly updated
         q2m[$BG],q2m[$ADJ],      // possibly updated
         mwave_surfemiss[$BG],    // r/o
         mwave_surfemiss[$ADJ],   // r/o
         totcol_ozone[$BG],       // r/o
         totcol_ozone[$ADJ],      // r/o
         cloud_top_press[$BG],    // r/o
         cloud_top_press[$ADJ],   // r/o
         cloud_amount[$BG],       // r/o
         cloud_amount[$ADJ],      // r/o
    FROM index, hdr, sat, rtovs, rtovs_slev
  WHERE  obstype = $satem
     AND (obschar.codetype = $tovs OR obschar.codetype = $rtovs)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
