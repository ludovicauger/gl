//
//-- ODB/SQL file 'sathdr_screen_rtovs.sql'
//
//   Last updated:  01-Feb-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_screen_rtovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         failure_1dvar,           // possibly uppdated
         iterno_conv_1dvar,       // possibly uppdated
         channel_1dvar[0:1],      // possibly updated
         error_1dvar,             // possibly updated
         iterno_1dvar,            // possibly uppdated
         presat_flags,            // possibly uppdated
         numchan,                 // r/o
         cloud_cover,             // r/o
         dataproc,                // r/o
         landsea,                 // r/o
         loc_counter,             // r/o
         vertsign[1:2],           // r/o
         vertsign[3:4],           // r/o Integer
         predictor[9:16],         // possibly updated
         skintemp,                // r/o
         landsurf_height,         // r/o
         ozone,                   // r/o
         solar_elevation,         // r/o
         press[$BG],press[$ADJ],                     // r/o
         q2m[$BG],q2m[$ADJ],                         // possibly updated
         t2m[$BG],t2m[$ADJ],                         // possibly updated
         skintemp[$BG],skintemp[$ADJ],               // possibly updated
         cloud_amount[$BG],cloud_amount[$ADJ],       // possibly updated
         cloud_top_press[$BG],cloud_top_press[$ADJ], // possibly updated
         mwave_surfemiss[$BG],mwave_surfemiss[$ADJ], // possibly updated
         surfpress[$BG],surfpress[$ADJ],             // possibly updated
         totcol_ozone[$BG],totcol_ozone[$ADJ],       // possibly updated
    FROM index, hdr, sat, rtovs, rtovs_slev, rtovs_pred
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
