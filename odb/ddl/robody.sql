//
//-- ODB/SQL file 'robody.sql'
//
//   Last updated:  19-Sep-2002
//

READONLY;

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robody AS   
  SELECT entryno, varno,               // r/o
         anflag UPDATED,                           // possibly updated
         event1@body UPDATED, status@body UPDATED, // possibly updated
         an_depar UPDATED, fg_depar UPDATED,       // possibly updated
         hires@update[1:$NMXUPD] UPDATED,          // possibly updated
         lores@update[1:$NMXUPD] UPDATED,          // possibly updated
         initial@update[1:$NMXUPD] UPDATED,        // possibly updated
         final@update[1:$NMXUPD] UPDATED,          // possibly updated
         fg_check[1:2] UPDATED,                    // possibly updated

// Yannick - Note hardcoded 2 :-(
//         obsens[1:1]@update[1:$NMXUPD] UPDATED,   // doesn t work yet;
// the following works, though:
         obsens_1@update[1:$NMXUPD] UPDATED,
         obsens_2@update[1:$NMXUPD] UPDATED,
//         obsens_3@update[1:$NMXUPD] UPDATED,
//         obsens_4@update[1:$NMXUPD] UPDATED,
//         obsens_5@update[1:$NMXUPD] UPDATED,
//         obsens_6@update[1:$NMXUPD] UPDATED,
//         obsens_7@update[1:$NMXUPD] UPDATED,
//         obsens_8@update[1:$NMXUPD] UPDATED,
//         obsens_9@update[1:$NMXUPD] UPDATED,
//         obsens_10@update[1:$NMXUPD] UPDATED,

	 obsvalue,                     // r/o
	 tbvalue,                      // r/o
	 tbvaluetl UPDATED,            // r/o
	 tbvaluead UPDATED,              // 
	 final_obs_error,              // r/o
         fg_error UPDATED,           // r/o
         fc_sens_obs UPDATED,      // r/o
         repres_error UPDATED,           // r/o
         obs_corr_ev[1:$NUMEV],          // r/o
         obs_corr_mask@errstat,          // r/o
         an_sens_obs UPDATED,            // r/o
         pers_error,                   // r/o
         press, press_rl,              // r/o
         varbc_ix,                     // r/o
         biascorr,                     // r/o
         tcwv_fg UPDATED, 
         aux_1,                    // r/o
         aux_3 UPDATED,            // possibly updated
  FROM   timeslot_index, index, hdr, body, update[1:$NMXUPD], errstat
  WHERE	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
    AND  kset = $kset
;
