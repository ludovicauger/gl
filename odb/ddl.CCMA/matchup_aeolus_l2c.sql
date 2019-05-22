//
//-- ODB/SQL file 'matchup_aeolus_l2c.sql'
//

SET $tslot = -1;
SET $pe = 0;
SET $sensor = -1;
SET $hdr_min = 1; // Here: the smallest procid (=global poolno) of the obs.grp. (ECMA)
SET $hdr_max = 0; // Here: the number of pools in (output) ECMA-database

CREATE VIEW matchup_aeolus_l2c AS
  SELECT seqno  READONLY,            // r/o
         entryno  READONLY,          // r/o
         u_an@aeolus_l2c   UPDATED,  
         v_an@aeolus_l2c  UPDATED,
         hlos_an@aeolus_l2c  UPDATED
    FROM timeslot_index, index, hdr, body, aeolus_l2c
   WHERE target > 0
     AND 1 <= procid - $hdr_min + 1 <= $hdr_max
     AND (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND report_status.active@hdr
     AND datum_status.active@body
     AND obstype = $lidar AND codetype = $aeolus AND sensor = 130
     AND paral($pe, procid - $hdr_min + 1)
;

