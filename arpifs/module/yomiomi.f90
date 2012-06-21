      MODULE YOMIOMI

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    variables and switches for minimisation IO scheme.
! LINMEM  : .T. = MINIMISATION WORKING SPACE IN-CORE
!           .F. = MINIMISATION WORKING SPACE ON DISK
! LWARM   : .T. = WARM RESTART OF THE MINIMISATION
!           .F. = COLD RESTART OF THE MINIMISATION
! NFVATRA : MIO PACKAGE FILE REFERENCE (minimisation work file)
! CFVATRA: full pathname for the work file (minimisation)
! NBLIOMI : MIO RECORD LENGTH FOR PAIRS OF VECTORS
! NBLIODK : MIO RECORD LENGTH FOR DIAGONAL OF HESSIAN
! NMUPD   : NUMBER OF UPDATES IN MINIMISATION CODES (specified if .not.linmem.)
! NMTRA   : Memory allocated for the descent algorithm (Internal only,
!             its value is implied by NMUPD)
      CHARACTER CFVATRA*128 
      INTEGER NFVATRA 
      INTEGER NBLIOMI 
      INTEGER NBLIODK 
      INTEGER NMUPD 
      INTEGER NMTRA 
      LOGICAL LINMEM 
      LOGICAL LWARM 
!     ------------------------------------------------------------------
      END MODULE YOMIOMI
