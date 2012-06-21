//
//-- ODB/SQL file 'matchup_atovs_pred.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
SET $obstype = 0;
SET $codetype = 0;
SET $all = 1;
SET $pe = 0;

CREATE VIEW matchup_atovs_pred AS
  SELECT seqno,                             // r/o
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@atovs_pred/"          // update all non-MDIs
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND obstype = $satem
     AND obschar.codetype = $atovs
     AND status.active
     AND paral($pe, procid)
;
