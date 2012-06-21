//
//-- ODB/SQL file 'satmlev_ssmitrmm.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satmlev_ssmitrmm AS
  SELECT seqno  READONLY,         // r/o MUST BECOME FIRST
         clw[$BG],clw[$ADJ],      // possibly updated
         q[$BG],q[$ADJ],          // possibly updated
         press,                   // possibly updated
         temp[$BG],temp[$ADJ],    // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_mlev
 WHERE   obstype = $satem
   AND   obschar.codetype = $ssmi
   AND   (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
