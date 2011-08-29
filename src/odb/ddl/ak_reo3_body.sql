//
//-- ODB/SQL file 'ak_reo3_body.sql'
//
//   New:  13-Jul-2005
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW ak_reo3_body AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         nak,                          // r/o
         pak[1:$mx_ak],                // r/o
         wak[1:$mx_ak],                // r/o
         apak[1:$mx_ak]                // r/o
    FROM timeslot_index, index, hdr, sat, reo3, reo3_body
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND kset = $kset
     AND obstype = $satem AND codetype = $reo3
;
