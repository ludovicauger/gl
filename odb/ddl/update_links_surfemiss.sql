//
//-- ODB/SQL file 'update_links_surfemiss.sql'
//
//   Last updated:  01-May-2010
//

SET $codetype=-1;
UPDATED;

CREATE VIEW update_links_surfemiss AS
  SELECT surfemiss_body
    FROM surfemiss, hdr
    WHERE obstype = $satem and  codetype=$codetype
;
