//
//-- ODB/SQL file 'mkglobstab_atovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW mkglobstab_atovs AS
  SELECT seqno,
         predictor[3],
         predictor[13],
         skintemp[1:$NMXUPD],
   FROM  index, hdr, sat, atovs, atovs_pred
  WHERE  
//       tslot > 0 AND
         (obstype = $satem AND obschar.codetype = $atovs)
;
