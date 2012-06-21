//
//-- ODB/SQL file 'satpred_tovsrtovs.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satpred_tovsrtovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         predictor[1:16],         // r/o
  FROM   index, hdr, sat, rtovs, rtovs_pred
  WHERE	 obstype = $satem
    AND  (obschar.codetype = $tovs OR obschar.codetype = $rtovs)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
