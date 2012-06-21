//
//-- ODB/SQL file 'hop_canari_robody.sql'
//
//   Last updated:  01-08-2000
//

SET $kset = 0;

CREATE VIEW hop_canari_robody AS
  SELECT seqno,
         varno,
         press,
         press_rl,
         obsvalue,
#ifdef CANARI
         mf_log_p,
#endif
         final_obs_error,
         an_depar,
         fg_depar,
#ifdef CANARI
         mf_stddev,
#endif
         fg_error
  FROM   index, hdr, body, errstat, update
  WHERE  kset = $kset
;
