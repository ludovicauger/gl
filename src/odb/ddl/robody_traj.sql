
//
//-- ODB/SQL file 'robody_traj.sql'
//
//   Last updated: 04/04/2010 A. Fouilloux Remove tcwv_fg
//

READONLY;

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robody_traj AS    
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
         final_obs_error UPDATED,                  // possibly updated
         obs_error@errstat,
         repres_error,                 // r/o
         fg_error,    // r/o
         pers_error,                   // r/o
         obsvalue UPDATED,             // possibly updated (twin exp)
         vertco_reference_1, 
         vertco_reference_2,              // r/o
         varbc_ix,                     // r/o
         biascorr UPDATED,                         // possibly updated
         biasctrl,                 // r/o 
         aux_1,                    // r/o
         surfemiss UPDATED,
// For GNSSRO only
         bg_refractivity UPDATED,           // possibly updated
         bg_dndz UPDATED,          // possibly updated
         bg_layerno UPDATED,            // possibly updated
         obs_tvalue,                      // r/o for gnssro (MF) to be cleaned
         obs_zvalue,                    // r/o for gnssro (MF) to be cleaned
         bg_tvalue UPDATED,            // possibly updated for gnssro (MF) to be cleaned
  FROM   timeslot_index, index, hdr, body, update[1:$NMXUPD], errstat
  WHERE	 (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
    AND  kset = $kset
;
