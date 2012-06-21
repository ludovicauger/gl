//
//-- ODB/SQL file 'carcfo.sql'
//
//   Last updated:  01-12-2000
//

CREATE VIEW carcfo AS
  SELECT  varno,
          press_rl,
          mf_log_p
  FROM    body, update
;
