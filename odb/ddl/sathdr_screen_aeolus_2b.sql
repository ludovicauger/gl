//
//-- ODB/SQL file 'sathdr_screen_aeolus_2b.sql'
//
//   Created:  2-Feb-2005
//

UPDATED;
SET $kset = 0;
SET $LEVELS = 60;
CREATE VIEW sathdr_screen_aeolus_2b AS
SELECT seqno READONLY,
       azimuth UPDATED,                    // possibly updated
       channel UPDATED,                    // possibly updated
       aeolus_bin2b UPDATED,                    // possibly updated
       aeolus_hlos_method UPDATED,              // possibly updated
       cog_x UPDATED,                    // possibly updated
       cog_y UPDATED,                    // possibly updated
       cog_zbase UPDATED,                    // possibly updated
       cog_ztop UPDATED,                    // possibly updated
       hlos UPDATED,                    // possibly updated
       hlos_err UPDATED,                // possibly updated
FROM index, hdr, sat, aeolus_2b
WHERE kset = $kset
;
