//
//-- ODB/SQL file 'sathdr_scat.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW sathdr_scat AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         track,                   // r/o
         cellno,                  // r/o
         prodflag,                // r/o
         uwi_esa[1:2],            // r/o
  FROM   timeslot_index, index, hdr, sat, scatt
  WHERE	 obstype = $scatt
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
