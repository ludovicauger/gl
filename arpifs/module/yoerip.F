      MODULE YOERIP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Real time related variables for ECMWF radiation: updated UPDTIER

!     RIP0M  : I0 WEIGHTED BY THE DISTANCE EARTH-SUN

!     RCODECM: COSINE OF THE DECLINATION
!     RSIDECM:   SINE OF THE DECLINATION

!     RCOVSRM: COSINE OF TRUE SOLAR TIME
!     RSIVSRM:   SINE OF TRUE SOLAR TIME

      REAL RIP0M 
      REAL RCODECM 
      REAL RSIDECM 
      REAL RCOVSRM 
      REAL RSIVSRM 
!     ------------------------------------------------------------------
      END MODULE YOERIP
