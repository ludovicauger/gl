//
//-- ODB/SQL file 'satmlev_tovsrtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satmlev_tovsrtovs AS
  SELECT seqno  READONLY,         // r/o MUST BECOME FIRST
         press,                   // r/o
         temp[$BG],temp[$ADJ],    // possibly updated
         q[$BG],q[$ADJ],          // possibly updated
         ozone[$BG],ozone[$ADJ],  // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_mlev
 WHERE   obstype = $satem
   AND   (obschar.codetype = $tovs OR obschar.codetype = $rtovs)
   AND   (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
