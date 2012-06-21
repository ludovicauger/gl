//
//-- ODB/SQL file 'matchup_atovs_pred.sql'
//
//   Last updated:  17-May-2001
//

SET $tslot = -1;
SET $pe = 0;

CREATE VIEW matchup_atovs_pred AS
  SELECT seqno  READONLY,                         // r/o
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@atovs_pred/"          // update all non-MDIs
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
     AND obstype = $satem
     AND obschar.codetype = $atovs
     AND status.active
     AND paral($pe, procid)
;
