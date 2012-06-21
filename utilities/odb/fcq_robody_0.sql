SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW fcq_robody_0 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press, press_rl, obsvalue, biascorr,
   final[1]                                       //  update
FROM  index, hdr, body, update
WHERE  (obstype = $obstype) AND (obschar.codetype = $codetype)
