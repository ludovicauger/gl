//
//-- ODB/SQL file 'cavodk_robody.sql'
//
//   Last updated:  01-12-2000
//

CREATE VIEW cavodk_robody AS
  SELECT  seqno,
          varno,
          anflag@body,
          press_rl,
          obs_error,
          repres_error,
          fg_error,
          fg_depar,
          mf_log_p,
          mf_stddev,
          fg_check[2:2]
  FROM    index, hdr, body, errstat, update
;
