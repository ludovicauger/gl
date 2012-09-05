//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  17-May-2001
//

UPDATED;
SET $kset = 0;

CREATE VIEW sathdr_screen_atovs AS
  SELECT seqno  READONLY,                  // r/o; MUST BECOME FIRST
         scanpos@radiance  READONLY,       // r/o
         zenith@sat  READONLY,             // r/o
         azimuth  READONLY,                // r/o
         t2m,                              // possibly updated
         surface_class,                    // possibly updated
         skintemper,                       // possibly updated
         skintemp[1:$NMXUPD]@radiance,     // possibly updated
         cldptop[1:3],                     // possibly updated
         cldne[1:3],                       // possibly updated
         cldcover,
         solar_zenith@sat   READONLY,      // r/o
         solar_azimuth@sat  READONLY,      // r/o
         scatterindex_89_157 UPDATED,
         scatterindex_23_89 UPDATED,
         scatterindex_23_165 UPDATED,
         lwp_obs UPDATED,
         asr_pcloudy_high,                 // updated
         asr_pcloudy_middle  READONLY,     // r/o
    FROM index, hdr, sat, radiance, modsurf
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
