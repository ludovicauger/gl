//
//-- ODB/SQL file 'getsfcobsid.sql'
//
//   Last updated:  30-Jul-2010
//

READONLY;

CREATE VIEW getsfcobsid AS
      SELECT DISTINCT 
        statid, 
        codetype, 
        varno, 
        int(ppcode is not NULL) as intppcode,
        int(lldegrees(lat))*int(codetype in (1,3,11,14,24,110,140,256,257,258))-9999*int(codetype not in (1,3,11,14,24,110,140,256,257,258)) as intlat,
        int(lldegrees(lon))*int(codetype in (1,3,11,14,24,110,140,256,257,258))-9999*int(codetype not in (1,3,11,14,24,110,140,256,257,258)) as intlon
      FROM hdr, body, conv_body
      WHERE obstype in ($synop,$dribu,$paob) and varno in ($ps,$apdss) and obsvalue is not NULL
      ORDERBY codetype, statid
;

// Notes:
// 1. if the elements in the SELE.CT are changed, remember to update varbc_sfcobs.F90
// 2. if the list of varno in the WHE.RE are changed, remember to update
//        hdepart.F90, hretr.F90, hop.F90, hoptl.F90, and hopad.F90
// 3. the codetypes (1,3,110,140,256,257,258) indicate a priori fixed, non-moving stations

