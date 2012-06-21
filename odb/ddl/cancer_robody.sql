//
//-- ODB/SQL file 'cancer_robody.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW cancer_robody AS
  SELECT seqno,
         varno,
         anflag@body,
         press,
         press_rl,
         mf_log_p,
         an_depar,
         fg_depar,
         mf_stddev,
         fg_error,
         final_obs_error,
         fg_check[1]
  FROM   index, hdr, body, errstat, update
;
