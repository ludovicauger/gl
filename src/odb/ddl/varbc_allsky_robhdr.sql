//
//-- ODB/SQL file 'varbc_allsky_robhdr.sql'
//
//   For setting VarBC group indices

READONLY;

CREATE VIEW varbc_allsky_robhdr AS
  SELECT seqno,
         satellite_identifier@sat,
         sensor,
  FROM   index, hdr, sat
  WHERE  codetype = $ssmi AND obstype == 7 AND (sensor == 6 OR sensor == 10 OR sensor == 9 
          OR sensor == 17 OR sensor == 43 OR sensor == 30)
;
