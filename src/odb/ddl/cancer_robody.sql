//
//-- ODB/SQL file 'cancer_robody.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW cancer_robody AS
  SELECT seqno,
         varno,
         anflag@body UPDATED,
         press,
         press_rl,
#ifdef CANARI
         mf_log_p,
#endif
         an_depar,
         fg_depar,
#ifdef CANARI
         mf_stddev,
#endif
         fg_error,
         final_obs_error,
         fg_check[1] UPDATED
  FROM   index, hdr, body, errstat
;
