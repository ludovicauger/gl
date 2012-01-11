//
//-- ODB/SQL file 'robody_mwave_get_ssmi.sql'
//

READONLY;

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robody_mwave_get_ssmi AS

  SELECT seqno,                           // MDBONM (used to build MLNKH2B)
         vertco_reference_1@body,         // MDBPPP
         datum_status@body,               // MDBDSTA body
         obsvalue,                        // MDBVAR
         tbvaluead@allsky_body,           // MDB_TBVALUEAD   body
         final_obs_error,                 // MDBFOE   errstat
         datum_tbflag@allsky_body,        // MDB_DATUM_TBFLAG allsky_body
	     mwemis_sat_2,                    // MDB_MWEMIS_SAT_AT_ALLSKY_BODY (to be cleaned...)
  FROM   timeslot_index, index, hdr, body, errstat, allsky_body, surfemiss_body

  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND varno == 119 
     AND (sensor== 6 OR sensor == 10 OR sensor == 9 OR sensor == 17 OR sensor
== 43 OR sensor == 30)
;
