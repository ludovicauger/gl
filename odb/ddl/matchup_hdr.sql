//
//-- ODB/SQL file 'matchup_hdr.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_hdr AS
  SELECT seqno  READONLY,      // r/o
         status,               // update
         event1,               // update
    FROM timeslot_index, index, hdr
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active
     AND paral($pe, procid)
;
