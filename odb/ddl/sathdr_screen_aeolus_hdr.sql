//
//-- ODB/SQL file 'sathdr_screen_aeolus_hdr.sql'
//
//   Created:  2-Feb-2005
//

UPDATED;
//SET $LEVELS = 60;
SET $kset = 0;
CREATE VIEW sathdr_screen_aeolus_hdr AS
SELECT seqno READONLY,
       aeolus_hdr.len READONLY,
       aeolus_1b.len READONLY,
       aeolus_auxmet.len READONLY,
       aeolus_2b.len READONLY,
       lev,
       ptop,
       pnom,
       ztop,
       znom,
       u, 
       v, 
       t,
       rh,
       q,
       cc,
       clwc,
       ciwc,
       error_t,
       error_rh,
       error_p,
       aeolus_hdrflag,
FROM index, hdr, sat, aeolus_hdr, aeolus_auxmet
WHERE kset = $kset
;
