SUBROUTINE ELSIN(LDNMI,LDDFI)

!**** *ELSIN* - LAM Initialization
!     Purpose :  Initialize by NMI or Digital filters
!     -------

!** Interface :
!   ----------
!              *CALL* *ELSIN( )
!              Explicit arguments :
!              -------------------
!                 LDNMI : logical equal TRUE if NMI
!                 LDDFI : logical equal TRUE if Digital filters
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ELSWFC : write two idem compacted lateral boundary files
!                     to be used in the initialization
!            DFI  : Digital filters routine
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq    *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-07-16
!        V. Ivanovici : 92-11-13
!        Modified : 95-06-04  F90-LD
!        Modified : 97-07-10  Patrick Le Moigne: change call to dfi
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT

!----------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDNMI 
LOGICAL           ,INTENT(IN)    :: LDDFI 

!----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "dfi.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSIN',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!*    1. Normal Mode Initialization call
!    -----------------------------------

IF (LDNMI) THEN
  WRITE(UNIT=NULOUT,FMT='(A)') 'NMI NOT YET IMPLENTED'
ENDIF
!----------------------------------------------------------------------

!*    2. Digital filters initialization call
!    -----------------------------------------------------

IF (LDDFI) THEN
  CALL DFI
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSIN',1,ZHOOK_HANDLE)
END SUBROUTINE ELSIN
