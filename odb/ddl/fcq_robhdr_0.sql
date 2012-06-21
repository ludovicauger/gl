READONLY;

SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW fcq_robhdr_0 AS
SELECT  
   body.len,
   obstype, sitedep,    //  tables hdr integer
   obschar, date, time, lat, lon, statid       //  table hdr
FROM  index, hdr
WHERE  (obstype = $obstype) AND (obschar.codetype = $codetype)
