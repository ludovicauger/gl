//
//-- ODB/SQL file 'satbody_ssmitrmm.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;


CREATE VIEW satbody_ssmitrmm AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         radcost,                 // possibly updated
         depar,                   // possibly updated
         frequency,               // possibly updated
         bandwidth,               // possibly updated
         polarisation,            // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_body
   WHERE obstype = $satem
     AND obschar.codetype = $ssmi
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
