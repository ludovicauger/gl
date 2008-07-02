//
//-- ODB/SQL file 'update_hdr_4.sql'
//
//   Last updated:  14-Feb-2008
//

READONLY;

CREATE VIEW update_hdr_4 AS
  SELECT body READONLY,      // body.offset & body.len @ hdr, in this order
         atovs_body UPDATED, // atovs_body.offset & atovs_body.len @ atovs; to be updated
    FROM hdr, sat, atovs
   WHERE obstype = $satem and codetype = $atovs
;
