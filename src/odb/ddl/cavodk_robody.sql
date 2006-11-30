//
//-- ODB/SQL file 'cavodk_robody.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW cavodk_robody AS
  SELECT  seqno,
          varno,
          anflag@body UPDATED,
          press_rl,
          obs_error,
          repres_error,
          fg_error,
          fg_depar,
#ifdef CANARI
          mf_log_p,
          mf_stddev,
#endif
          fg_check[2] UPDATED
  FROM    index, hdr, body, errstat
;
