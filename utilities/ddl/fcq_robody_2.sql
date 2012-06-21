CREATE VIEW fcq_robody_2 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press_rl, obsvalue, biascorr,
   final[1]                                       //  update
FROM  index, hdr, body, update
WHERE  (obstype = $synop)
 AND   ((obschar.codetype = 21) OR (obschar.codetype = 24))
