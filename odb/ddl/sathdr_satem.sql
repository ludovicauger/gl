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
         satem_instdata,          // r/o
         satem_dataproc,          // r/o
  FROM   index, hdr, sat
  WHERE	 obstype = $satem
    AND  (codetype = $satem500 OR codetype = $satem250)
//  AND  (obschar.codetype = $satem500 OR obschar.codetype = $satem250)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
