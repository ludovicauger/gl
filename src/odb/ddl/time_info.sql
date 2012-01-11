//
// Created by Anne Fouilloux - 13/04/2010
//
CREATE VIEW time_info AS
SELECT distinct andate,antime, inidate, initime, timeslot, enddate, endtime
FROM   desc, timeslot_index
ORDERBY timeslot
;
