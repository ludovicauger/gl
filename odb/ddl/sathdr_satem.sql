//
//-- ODB/SQL file 'sathdr_satem.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_satem AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         instdata@satem,          // r/o
         dataproc@satem,          // r/o
  FROM   index, hdr, sat, satem
  WHERE	 obstype = $satem
    AND  (obschar.codetype = $satem500 OR obschar.codetype = $satem250)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
