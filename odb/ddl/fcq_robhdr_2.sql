READONLY;

CREATE VIEW fcq_robhdr_2 AS
SELECT  
   body.len,
   obstype, sitedep,          //  tables hdr integer
   date, time, lat, lon, statid       //  table hdr
FROM  index, hdr
WHERE  (obstype = $synop)
 AND   ((obschar.codetype = 21) OR (obschar.codetype = 24))
