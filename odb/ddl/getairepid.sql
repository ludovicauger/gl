//
//-- ODB/SQL file 'getairepid.sql'
//
//   Last updated:  30-Jun-2005
//

READONLY;

CREATE VIEW getairepid AS
     SELECT DISTINCT statid, codetype
//                                   , flight_phase
      FROM hdr, body
      WHERE obstype==$airep and varno==2 and obsvalue IS NOT NULL
        and (flight_phase==3 or flight_phase==4 or vertco_reference_1<= 30000.)
      ORDERBY codetype, statid
;
