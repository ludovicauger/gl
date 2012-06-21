//
//-- ODB/SQL file 'caviso_robody.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW caviso_robody AS
  SELECT seqno,
         varno,
         rdbflag@body,
         anflag,
         press,
         press_rl,
#ifdef CANARI
         mf_log_p,
#endif
         obsvalue,
         an_depar,
         fg_depar,
         final_obs_error,
         fg_error,
         fg_check[1:2]
  FROM   index, hdr, body, errstat, update
;
