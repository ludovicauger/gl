//
//-- ODB/SQL file 'sathdr_screen_aeolus_1b.sql'
//
//   Created:  2-Feb-2005
//

UPDATED;
SET $kset = 0;
CREATE VIEW sathdr_screen_aeolus_1b AS
SELECT seqno READONLY,
       azimuth READONLY,
       channel READONLY,
       aeolus_bin1b READONLY,
       aeolus_meas READONLY,
       lat@aeolus_1b READONLY,
       lon@aeolus_1b READONLY,
       altitude READONLY,
FROM index, hdr, sat, aeolus_1b
WHERE kset = $kset
;
