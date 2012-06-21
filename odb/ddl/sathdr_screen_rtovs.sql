//
//-- ODB/SQL file 'sathdr_screen_rtovs.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW sathdr_screen_rtovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         failure_1dvar,           // possibly uppdated
         iterno_conv_1dvar,       // possibly uppdated
         channel_1dvar[0:1],      // possibly updated
         error_1dvar,             // possibly updated
         iterno_1dvar,            // possibly uppdated
         presat_flags,            // possibly uppdated
         numchan READONLY,                 // r/o
         cloud_cover  READONLY,             // r/o
         dataproc  READONLY,                // r/o
         landsea  READONLY,                 // r/o
         loc_counter  READONLY,             // r/o
         vertsign[1:2]  READONLY,           // r/o
         vertsign[3:4]  READONLY,           // r/o Integer
         predictor[9:16],         // possibly updated
         skintemp  READONLY,                // r/o
         landsurf_height  READONLY,         // r/o
         ozone  READONLY,                   // r/o
         solar_elevation  READONLY,         // r/o
         press[$BG]  READONLY,press[$ADJ]  READONLY,                     // r/o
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
