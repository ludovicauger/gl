//
//-- ODB/SQL file 'caredo_robhdr_2.sql'

READONLY;

CREATE VIEW caredo_robhdr_2 AS
  SELECT seqno,obstype,
         sortbox, 
  FROM    hdr
  ORDERBY obstype , sortbox
;
