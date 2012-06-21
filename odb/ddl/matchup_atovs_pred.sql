//
//-- ODB/SQL file 'matchup_atovs_pred.sql'
//
//   Last updated:  28-Jan-2005
//

SET $tslot = -1;
SET $pe = 0;
SET $sensor = -1;
SET $kset = 1; // Here: the smallest procid (=global poolno) of the obs.grp.

CREATE VIEW matchup_atovs_pred AS
  SELECT seqno  READONLY,                         // r/o
	 co2inc_s,                            // update all non-MDIs
	 co2aner_s,                           // update all non-MDIs
	 co2_s[1:$NMXUPD],                    // update all non-MDIs
	 co2inc_t,                            // update all non-MDIs
	 co2aner_t,                           // update all non-MDIs
	 co2_t[1:$NMXUPD],                    // update all non-MDIs
	 tropo,                               // update all non-MDIs
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@atovs_pred/"          // update all non-MDIs
    FROM timeslot_index, index, hdr, sat, atovs, atovs_pred
   WHERE target > 0
     AND (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active
     AND obstype = $satem
     AND codetype = $atovs
     AND (($sensor == -1) OR (sensor == $sensor))
     AND paral($pe, procid - $kset + 1)
;
