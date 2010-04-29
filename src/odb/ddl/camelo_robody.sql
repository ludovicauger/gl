//
//-- ODB/SQL file 'camelo_robody.sql'
//
//   Last updated:  10-Oct-2001
//

UPDATED;

CREATE VIEW camelo_robody AS
  SELECT seqno READONLY,
         varno READONLY,
         rdbflag@body,
         anflag,
         press,
         press_rl,
         obsvalue,
#ifdef CANARI
         mf_log_p,
#endif
         final_obs_error,
         obs_error,
         repres_error,
         pers_error
  FROM   index, hdr, body, errstat
;
