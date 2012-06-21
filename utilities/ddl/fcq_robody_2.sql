READONLY;

CREATE VIEW fcq_robody_2 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press_rl, obsvalue, biascorr,
   final                                       //  update
FROM  index, hdr, body, update_1
WHERE  (obstype = $synop)
 AND   ((obschar.codetype = 21) OR (obschar.codetype = 24))
