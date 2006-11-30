//
//-- ODB/SQL file 'satpred_level1cgeos.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW satpred_level1cgeos AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         predictor[1:16],         // r/o
  FROM   timeslot_index, index, hdr, sat, atovs, atovs_pred
  WHERE	 obstype = $satem
    AND  codetype = $rad1c
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
