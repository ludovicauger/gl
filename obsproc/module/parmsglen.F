      MODULE PARMSGLEN

      IMPLICIT NONE

#ifdef CRAY
      INTEGER, PARAMETER :: jp_max_int_msglen=100000 
#else
      INTEGER, PARAMETER :: jp_max_int_msglen=200000 
#endif
      INTEGER, PARAMETER :: jp_max_real_msglen=100000 

      END MODULE PARMSGLEN
