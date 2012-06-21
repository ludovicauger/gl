//
//-- ODB/SQL file 'satslev_ssmitrmm.sql'
//
//   Last updated:  01-Feb-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satslev_ssmitrmm AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         surfpress[$BG],          // possibly updated
         skintemp[$BG],           // possibly updated
         t2m[$BG],                // possibly updated
         q2m[$BG],q2m[$ADJ],      // possibly updated
         pwc[$BG],pwc[$ADJ],      // r/o
         clw[$BG],clw[$ADJ],      // r/o
         u10m[$BG],v10m[$BG],     // r/o
         wspeed10m[$ADJ],         // r/o
         indep_clw,               // r/o
         indep_pwc,               // r/o
         indep_wspeed10m,         // r/o
    FROM index, hdr, sat, ssmi, ssmi_slev
  WHERE  obstype = $satem
     AND obschar.codetype = $ssmi
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
