//
//-- ODB/SQL file 'ecmwf_matchup_atovs_pred.sql'
//
//   updated     :  22-Jun-2005
//   Last updated:  22-Apr-2009
//   revert back to what we had in CY31R2 i.e.
//   paral($pe, procid - $hdr_min + 1)
//   and NOT paral($pe, target - $hdr_min + 1)
//   It was wrong from CY32R2
//

SET $tslot = -1;
SET $pe = 0;
SET $sensor = -1;
SET $hdr_min = 1; // Here: the smallest procid (=global poolno) of the obs.grp. (ECMA)
SET $hdr_max = 0; // Here: the number of pools in (output) ECMA-database

CREATE VIEW ecmwf_matchup_atovs_pred AS
  SELECT seqno  READONLY,                         // r/o
	 co2inc_s,                            // update all non-MDIs
	 co2aner_s,                           // update all non-MDIs
	 co2_s[1:$NMXUPD],                    // update all non-MDIs
	 co2inc_t,                            // update all non-MDIs
	 co2aner_t,                           // update all non-MDIs
	 co2_t[1:$NMXUPD],                    // update all non-MDIs
	 tropo,                               // update all non-MDIs
     ctop[1:$NMXUPD],                    // update all non-MDIs
     camt[1:$NMXUPD],                    // update all non-MDIs
	 ctopinc,                            // update all non-MDIs
	 camtinc,                            // update all non-MDIs
	 predictor[14],                     // update all non-MDIs
         "/skintemp.*@atovs_pred/"          // update all non-MDIs

    FROM timeslot_index, index, hdr, sat, atovs, atovs_pred
   WHERE target > 0
     AND 1 <= procid - $hdr_min + 1 <= $hdr_max
     AND (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND status.active
     AND obstype = $satem
     AND codetype = $atovs
     AND (($sensor == -1) OR (sensor == $sensor))
     AND paral($pe, procid - $hdr_min + 1)
;
