//
//-- ODB/SQL file 'sathdr_satob.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_satob AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         comp_method,             // r/o
         instdata,                // r/o
         dataproc,                // r/o
         QI[1:3],                 // r/o
  FROM   index, hdr, sat, satob
  WHERE	 obstype = $satob
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
