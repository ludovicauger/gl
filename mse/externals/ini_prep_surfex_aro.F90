!     #######################################################
SUBROUTINE INI_PREP_SURFEX_ARO (PLAT0, PLON0, PRPK, PLAT1, PLON1, KNX,&
&  KNY, PDELX, PDELY, PRLOCEN, PRMUCEN, PRSTRET, LDFMREAD, LDFMWRIT)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!!****  *INI_PREP_SURFEX_ARO* - routine to initialize things
!!       for the preparation of externalised surface used in AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005
!!      Y. Seity    08/2006 Corrections for NEC prepsurfex (pbs LEN/=6)
!!      Y. Seity    03/2007 Tests for geometry coherence
!!      A. Alias    06/2007 New geometry added :GAUSS (LGAUSS,NGPTOTG)
!!      P.Marguinaud 11/2012 Use INI_PREP_SURFEX_AROA, B, C
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
REAL, INTENT(IN) :: PLAT0
REAL, INTENT(IN) :: PLON0
REAL, INTENT(IN) :: PRPK
REAL, INTENT(IN) :: PLAT1
REAL, INTENT(IN) :: PLON1
INTEGER, INTENT(IN) :: KNX
INTEGER, INTENT(IN) :: KNY
REAL, INTENT(IN) :: PDELX
REAL, INTENT(IN) :: PDELY
REAL, INTENT(IN) ::  PRLOCEN, PRMUCEN, PRSTRET
LOGICAL, INTENT (IN) :: LDFMREAD
LOGICAL, INTENT (IN) :: LDFMWRIT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ini_prep_surfex_aroa.h"
#include "ini_prep_surfex_arob.h"
#include "ini_prep_surfex_aroc.h"

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_ARO',0,ZHOOK_HANDLE)

CALL INI_PREP_SURFEX_AROA (LDFMREAD, LDFMWRIT)
CALL INI_PREP_SURFEX_AROB (PLAT0, PLON0, PRPK, PLAT1, PLON1, &
                         & PDELX, PDELY, PRLOCEN, PRMUCEN, PRSTRET)
CALL INI_PREP_SURFEX_AROC (CDFILETYPE='BUFFER')

IF (LHOOK) CALL DR_HOOK('INI_PREP_SURFEX_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE INI_PREP_SURFEX_ARO
