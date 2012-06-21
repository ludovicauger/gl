//
//-- ODB/SQL file 'matchup_atovs_pred.sql'
//
//   Last updated:  27-Feb-2003
//

SET $tslot = -1;
SET $pe = 0;
SET $sensor = -1;

CREATE VIEW matchup_atovs_pred AS
  SELECT seqno  READONLY,                         // r/o
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@atovs_pred/"          // update all non-MDIs
    FROM timeslot_index, index, hdr, sat, atovs, atovs_pred
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active
     AND obstype = $satem
     AND codetype = $atovs
//   AND obschar.codetype = $atovs
     AND (($sensor == -1) OR (sensor == $sensor))
     AND paral($pe, procid)
;
