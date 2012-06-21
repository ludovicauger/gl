//
//-- ODB/SQL file 'matchup_rtovs_pred.sql'
//
//   Last updated:  27-Feb-2003 (becomes obsolete soon)
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_rtovs_pred AS
  SELECT seqno READONLY,                             // r/o
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@rtovs_pred/"          // update all non-MDIs
    FROM timeslot_index, index, hdr, sat, rtovs, rtovs_pred
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND obstype = $satem
     AND obschar.codetype = $rtovs
     AND status.active
     AND paral($pe, procid)
;
