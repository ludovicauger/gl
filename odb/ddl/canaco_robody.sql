//
//-- ODB/SQL file 'canaco_robody.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW canaco_robody AS
  SELECT  seqno,
          varno,
          obstype,
          sortbox,
          entryno,
          anflag@body UPDATED, // CANACO, version#1 updates
          press,
          press_rl,
          obs_error,
          repres_error,
          fg_error,
          fg_depar,
#ifdef CANARI
          mf_log_p,
          mf_stddev
#endif
  FROM    index, hdr, body, errstat
  ORDERBY obstype, sortbox
;
