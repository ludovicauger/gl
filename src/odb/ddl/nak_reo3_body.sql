//
//-- ODB/SQL file 'nak_reo3_body.sql'
//
//   New:  12-Sep-2005
//

SET $tslot = -1;

CREATE VIEW nak_reo3_body AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         nak                           // r/o
//    FROM timeslot_index, index, hdr, sat, reo3, reo3_body
FROM   timeslot_index, index, hdr, body, sat, reo3, reo3_body, errstat
   WHERE (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
     AND obstype = $satem AND codetype = $reo3
;
