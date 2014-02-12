//
//-- ODB/SQL file 'varbc_sfcobs_robody.sql'
//
//   For setting VarBC group indices

READONLY;

CREATE VIEW varbc_sfcobs_robody AS
  SELECT seqno,
         entryno,
         varno,
         int(ppcode is not NULL)*ppcode as intppcode,
         varbc_ix@body UPDATED,
  FROM   index, hdr, body, conv_body
  WHERE  obstype in ($synop,$dribu,$paob) AND varno in ($ps,$apdss) and obsvalue is not NULL
;

// Notes:
// 1. if the elements in the SELE.CT are changed, remember to update varbc_sfcobs.F90
// 2. if the list of varno in the WHE.RE are changed, remember to update
//        hdepart.F90, hretr.F90, hop.F90, hoptl.F90, and hopad.F90

