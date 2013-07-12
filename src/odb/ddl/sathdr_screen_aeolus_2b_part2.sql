//
//-- ODB/SQL file 'sathdr_screen_aeolus_2b_part2.sql'
//
//   Created:  2-Feb-2005
//   Last modified: 11-Mar-2011
//

READONLY; // .. except where  UPDATED qualifier was found

SET $kset = 0;

CREATE VIEW sathdr_screen_aeolus_2b_part2 AS
  SELECT seqno,                        // r/o; MUST BE FIRST
         retrtype,                     // r/o; MUST BE SECOND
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
  WHERE ( ( kset = $kset ) AND ( retrtype@hdr = hlos_method * 10000 + channel * 100 + bin2b ) )
;
