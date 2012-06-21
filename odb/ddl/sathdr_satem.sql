//
//-- ODB/SQL file 'sathdr_satem.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW sathdr_satem AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         satem_instdata,          // r/o
         satem_dataproc,          // r/o
  FROM   timeslot_index, index, hdr, sat
  WHERE	 obstype = $satem
    AND  codetype IN ($satem500, $satem250)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
