READONLY;

CREATE VIEW fcq_robody_2 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press_rl, obsvalue, biascorr,
   final                                       //  update
FROM  index, hdr, body, update_1
WHERE  (obstype = $synop)
 AND   ((codetype = 21) OR (codetype = 24))
