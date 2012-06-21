CREATE VIEW cycle_biasprep_robhdr AS
SELECT  
   body.len,obschar, ident, sensor,                   //  table hdr
   date, time, lat, lon                      //  table hdr
FROM  hdr
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $atovs)
