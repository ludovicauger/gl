//
//-- ODB/SQL file 'canaco_robody.sql'
//
//   Last updated:  01-11-2000
//

CREATE VIEW canaco_robody AS
  SELECT  seqno,
          varno,
          obstype,
          sortbox,
          entryno,
          anflag@body,
          press,
          press_rl,
          obs_error,
          repres_error,
          fg_error,
          fg_depar,
          mf_log_p,
          mf_stddev
  FROM    index, hdr, body, errstat, update
  ORDERBY obstype, sortbox
;
