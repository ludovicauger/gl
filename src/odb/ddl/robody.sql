//
//-- ODB/SQL file 'robody.sql'
//
//   Last updated:  08/04/2010 A. Fouilloux Remove tcwv_fg
//

READONLY;

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robody AS   
  SELECT entryno, varno,               // r/o
         datum_anflag UPDATED,                           // possibly updated
         datum_event1@body UPDATED, datum_status@body UPDATED, // possibly updated
         an_depar UPDATED, fg_depar UPDATED,       // possibly updated
         hires@update[1:$NMXUPD] UPDATED,          // possibly updated
         lores@update[1:$NMXUPD] UPDATED,          // possibly updated
         initial@update[1:$NMXUPD] UPDATED,        // possibly updated
         final@update[1:$NMXUPD] UPDATED,          // possibly updated
         qc_a UPDATED,                    // possibly updated
         qc_l UPDATED,                    // possibly updated
         qc_pge UPDATED,                    // possibly updated

// Yannick - Note hardcoded 2 :-(
//         obs_diags[1:1]@update[1:$NMXUPD] UPDATED,   // doesn t work yet;
// the following works, though:
         obs_diags_1@update[1:$NMXUPD] UPDATED,
         obs_diags_2@update[1:$NMXUPD] UPDATED,
//         obs_diags_3@update[1:$NMXUPD] UPDATED,
//         obs_diags_4@update[1:$NMXUPD] UPDATED,
//         obs_diags_5@update[1:$NMXUPD] UPDATED,
//         obs_diags_6@update[1:$NMXUPD] UPDATED,
//         obs_diags_7@update[1:$NMXUPD] UPDATED,
//         obs_diags_8@update[1:$NMXUPD] UPDATED,
//         obs_diags_9@update[1:$NMXUPD] UPDATED,
//         obs_diags_10@update[1:$NMXUPD] UPDATED,

	 obsvalue,                     // r/o
	 obs_tvalue,                      // r/o for gnssro (MF) to be cleaned
	 obs_zvalue UPDATED,            // r/o for gnssro (MF) to be cleaned
	 bg_tvalue UPDATED,              // for gnssro (MF) to be cleaned
	 final_obs_error,              // r/o
         fg_error UPDATED,           // r/o
         fc_sens_obs UPDATED,      // r/o
         repres_error UPDATED,           // r/o
         obs_corr_ev[1:$NUMEV],          // r/o
         obs_corr_mask@errstat,          // r/o
         an_sens_obs UPDATED,            // r/o
         pers_error,                   // r/o
         vertco_reference_1, vertco_reference_2,              // r/o
         varbc_ix,                     // r/o
         biascorr,                     // r/o
         aux_1,                    // r/o
         aux_3 UPDATED,            // possibly updated
  FROM   timeslot_index, index, hdr, body, update[1:$NMXUPD], errstat
  WHERE	 (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
    AND  kset = $kset
;
