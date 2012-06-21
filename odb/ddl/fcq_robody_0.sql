READONLY;

SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW fcq_robody_0 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press, press_rl, obsvalue, biascorr,
   final                                       //  update
FROM  index, hdr, body, update_1
WHERE  (obstype = $obstype) AND (obschar.codetype = $codetype)
