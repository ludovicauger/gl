//
//-- ODB/SQL file 'varbc_airep_robhdr.sql'
//
//   For setting VarBC group indices

READONLY;

CREATE VIEW varbc_airep_robhdr AS
  SELECT seqno,
         statid, obstype, codetype,
  FROM   index, hdr
  WHERE  obstype == 2
;
