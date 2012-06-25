
//
//-- ODB/SQL file 'robody_traj.sql'
//
//   Last updated:  07-Nov-2002
//

READONLY;

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robody_traj AS    
  SELECT entryno, varno,               // r/o
         anflag UPDATED,                           // possibly updated
         event1@body UPDATED, status@body UPDATED, // possibly updated
         an_depar UPDATED, fg_depar UPDATED,       // possibly updated
         hires@update[1:$NMXUPD] UPDATED,          // possibly updated
         lores@update[1:$NMXUPD] UPDATED,          // possibly updated
         initial@update[1:$NMXUPD] UPDATED,        // possibly updated
         final@update[1:$NMXUPD] UPDATED,          // possibly updated
         fg_check[1:2] UPDATED,                    // possibly updated
         final_obs_error UPDATED,                  // possibly updated
         obs_error@errstat,
         repres_error,                 // r/o
         fg_error,    // r/o
         pers_error,                   // r/o
         obsvalue UPDATED,             // possibly updated (twin exp)
         tbvalue,                      // r/o
         press, press_rl,              // r/o
         varbc_ix,                     // r/o
         biascorr UPDATED,                         // possibly updated
         tcwv_fg UPDATED,             // possibly updated
         biasctrl,                 // r/o 
         aux_1,                    // r/o
         csr_pclear UPDATED,           // possibly updated
         csr_pcloudy UPDATED,          // possibly updated
         surfemiss UPDATED,            // possibly updated
         tbvaluetl UPDATED,            // possibly updated
         tbvaluead,                    // r/o
  FROM   timeslot_index, index, hdr, body, update[1:$NMXUPD], errstat
  WHERE	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
    AND  kset = $kset
;
