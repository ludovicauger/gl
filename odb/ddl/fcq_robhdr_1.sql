READONLY;

CREATE VIEW fcq_robhdr_1 AS
SELECT  
   body.len,
   obstype, sitedep,    //  tables hdr integer
   date, time, lat, lon, statid       //  table hdr
FROM  index, hdr
WHERE  (obstype = $synop)
 AND   ((obschar.codetype = 11) OR (obschar.codetype = 14))
