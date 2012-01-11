//
//-- ODB/SQL file 'sathdr_screen_aeolus_2b.sql'
//
//   Created:  2-Feb-2005
//   Last modified: 11-Mar-2008
//

READONLY; // .. except where  UPDATED qualifier was found

SET $kset = 0;
SET $sonde_type = -1;
CREATE VIEW sathdr_screen_aeolus_2b AS
  SELECT seqno,                        // r/o; MUST BE FIRST
         sonde_type,                   // r/o; MUST BE SECOND
         azimuth@aeolus_2b     UPDATED,          // possibly updated
         channel     UPDATED, // possibly updated
         bin2b       UPDATED, // possibly updated
         hlos_method UPDATED, // possibly updated
         cog_lat     UPDATED, // possibly updated
         cog_lon     UPDATED, // possibly updated
         cog_zbase   UPDATED, // possibly updated
         cog_ztop    UPDATED, // possibly updated
         hlos        UPDATED, // possibly updated
         hlos_err    UPDATED, // possibly updated
  FROM index, hdr, sat, aeolus_hdr, aeolus_2b
  WHERE ( ( kset = $kset ) AND 
          (   ( sonde_type@hdr = $sonde_type ) OR
              ( ( $sonde_type = -1 ) AND
                ( sonde_type@hdr = hlos_method * 10000 + channel * 100 + bin2b )
              )
          )
        )
;
