//
//-- ODB/SQL file 'flago_mobhdr.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW flago_mobhdr AS
SELECT
   seqno,
   abnob, mapomm,
   body.len,
   event1 UPDATED, blacklist UPDATED
FROM index, hdr
