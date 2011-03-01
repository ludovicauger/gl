//
//-- ODB/SQL file 'varbc_allsky_robody.sql'
//
//   For setting VarBC group indices

READONLY;

CREATE VIEW varbc_allsky_robody AS
  SELECT seqno,
         vertco_reference_1,          
         varbc_ix@body UPDATED,
  FROM   index, hdr, body
  WHERE  codetype = $ssmi AND obstype == 7 AND varno == 119 AND (sensor == 6 OR sensor == 10
         OR sensor == 9 OR sensor == 17 OR sensor == 43 OR sensor == 30)
;
