//
//-- ODB/SQL file 'camelo_robody.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW camelo_robody AS
  SELECT seqno,
         varno,
         rdbflag@body,
         anflag,
         press,
         press_rl,
         mf_log_p,
         final_obs_error,
         obs_error,
         repres_error,
         pers_error
  FROM   index, hdr, body, errstat, update
;
