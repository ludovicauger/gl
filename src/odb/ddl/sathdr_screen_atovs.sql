//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  17-May-2001
//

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
         clw,
         ciw,
    FROM index, hdr, sat, radiance, atovs, atovs_pred, modsurf
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
