//
//-- ODB/SQL file 'matchup_rtovs_pred.sql'
//
//   Last updated:  14-Jan-2001
//

SET $tslot = -1;
SET $obstype = 0;
SET $codetype = 0;
SET $all = 1;
SET $pe = 0;

CREATE VIEW matchup_rtovs_pred AS
  SELECT seqno,                             // r/o
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@rtovs_pred/"          // update all non-MDIs
    FROM index, hdr, sat, rtovs, rtovs_pred
   WHERE ($tslot = -1 OR tslot = $tslot)
     AND obstype = $satem
     AND obschar.codetype = $rtovs
     AND status.active
     AND paral($pe, procid)
;
