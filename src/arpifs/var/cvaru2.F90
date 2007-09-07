SUBROUTINE CVARU2

!**** *CVARU2*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM T, ln Ps TO P

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU2*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARU2* - convert T, ln(Ps) to mass field P

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 07:06:93
!      L Isaksen  06:06:95  - Reordering of spectral arrays
!      L Isaksen  05:05:96  - Adapted for Message Passing
!      E Holm     20:08:97  - Call to trmtos/trstom includes ozone
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG, NSPEC2
USE YOMSPJB  , ONLY : SPJB
USE YOMMP    , ONLY : NSPEC2V, NPSP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSPG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSP(NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sigam.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    TRANSPOSE SPECTRAL DATA TO VERTICAL COLUMNS
!           -------------------------------------------

IF (NPSP==1) ZSP=SPJB%SPR
CALL TRMTOS(PSPT =SPJB%TEM,PSPSP =ZSP,&
 &          PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

CALL SIGAM(1,NFLEVG,ZSPG,ZSPTG,ZSPSPG,NSPEC2V)
ZSPTG(:,:) = ZSPG(:,:)
ZSPSPG(:) = 0.0_JPRB

!*    3.    TRANSPOSE SPECTRAL DATA BACK TO LEVEL STRUCTURE
!           -----------------------------------------------

CALL TRSTOM(PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 &          PSPT =SPJB%TEM,PSPSP=ZSP)
IF (NPSP==1) SPJB%SPR=ZSP

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU2
