//
//-- ODB/SQL file 'robody_mwave_update_smos.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;
SET $all     = -1;

CREATE VIEW robody_mwave_update_smos AS

  SELECT seqno,                // r/o MUST BE FIRST hdr
         entryno,              //     
         varno,                //     MDBVNM   body
         obsvalue,             //     MDBVAR   body
         fg_depar,             //     MDBOMF   body
         datum_status@body,    //     MDBDSTA  body
         obs_error,            //     MDBOER   errstat

  FROM   timeslot_index, index, hdr, body, errstat, smos

  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 400 AND obstype == 7 AND varno == 190 AND polarisation == $all 
