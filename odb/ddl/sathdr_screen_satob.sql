//
//-- ODB/SQL file 'sathdr_screen_satob.sql'
//
//   Last updated:  15-Oct-2001
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_screen_satob AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         satid@sat,               // r/o
         comp_method,             // r/o
         tb@satob,                // r/o
         t@satob,                 // possibly updated
         zenith@satob,            // possibly updated
         shear@satob,             // possibly updated
         t200@satob,              // possibly updated
         t500@satob,              // possibly updated
         top_mean_t@satob,        // possibly updated
         top_wv@satob,            // possibly updated
         dt_by_dp@satob,          // possibly updated
         p_best@satob,            // possibly updated
         u_best@satob,            // possibly updated
         v_best@satob,            // possibly updated
         p_old@satob,             // possibly updated
         u_old@satob,             // possibly updated
         v_old@satob,             // possibly updated
         weight[1:43],            // possibly updated
    FROM index, hdr, sat, satob
   WHERE kset = $kset
     AND obstype = $satob 
;
