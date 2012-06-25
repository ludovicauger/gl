//
// Table Definition: surfemiss tables
//
CREATE TABLE surfemiss AS (
   surfemiss_body   @LINK, 
);

// filled in the screening and used by emiskf standalone code
CREATE TABLE surfemiss_body AS (

  mwemis_atlas[4] pk9real,   //  TO BE CLARIFIED! microwave emiss. from atlas under construction mean/std  - mean/std
  mwemis_sat[2] pk9real,     //  TO BE CLARIFIED! microwave emissivity from satellite tbs  new/old
  mwskin[2] pk9real,         //  TO BE CLARIFIED! microwave skin temperature  new/old
  mwatmo_trans pk9real,      //  TO BE CLARIFIED! atmospheric transmissivity
);
