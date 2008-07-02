//
//-- ODB/SQL file 'sathdr_screen_aeolus_1b.sql'
//
//   Created:  2-Feb-2005
//   Last modified: 13-Feb-2008
//

READONLY;
SET $kset = 0;
CREATE VIEW sathdr_screen_aeolus_1b AS
SELECT azimuth       READONLY,
       channel       READONLY,
       aeolus_bin1b  READONLY,
       aeolus_meas   READONLY,
       lat@aeolus_1b READONLY, // distinct from lat@hdr
       lon@aeolus_1b READONLY, // distinct from lon@hdr
       altitude      READONLY,
FROM index, hdr, aeolus_1b
WHERE ( ( kset = $kset ) AND ( sonde_type@hdr = 1 ) )
;
