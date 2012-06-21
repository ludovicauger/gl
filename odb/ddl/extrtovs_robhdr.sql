CREATE VIEW extrtovs_robhdr AS
SELECT  
   abnob, body.len,
   obschar, ident, landsea, dataproc, loc_counter,  //  tables hdr, rtovs integer
   date, time, lat, lon, modoro,                    //  table hdr
   ozone ,                                          //  table rtovs
   predictor[9:12]                                  //  table rtovs_pred
FROM  index, hdr, sat, rtovs, rtovs_pred
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $rtovs)
