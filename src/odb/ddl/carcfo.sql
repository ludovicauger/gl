//
//-- ODB/SQL file 'carcfo.sql'
//
//   Last updated:  10-Oct-2001
//

UPDATED;

CREATE VIEW carcfo AS
  SELECT  varno READONLY,
          press_rl,
#ifdef CANARI
          mf_log_p
#endif
  FROM    body
;
