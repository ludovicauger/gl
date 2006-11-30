//
//-- ODB/SQL file 'sathdr_screen_reo3.sql'
//
//   Created:  6-May-2003
//

UPDATED;
SET $kset = 0;
CREATE VIEW sathdr_screen_reo3 AS
SELECT seqno READONLY,
       solar_elevation READONLY,
FROM index, hdr, sat, reo3
WHERE kset = $kset
;
