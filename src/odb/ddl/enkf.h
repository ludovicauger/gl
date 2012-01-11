// Define up to $NMXENKF enkf-tables with
// the naming convention enkf_1 enkf_2, ..., enkf_<$NMXENKF>.
// Each of them has got exactly the same attributes.
// Note: It is up to the software to decide how many of these tables will
// actually be filled !!

#ifdef CCMA
CREATE TABLE enkf[1:$NMXENKF] AS (
  member          pk1int,             // enkf-member number
  hprior          pk9real,            // H(x)
);
#endif 
