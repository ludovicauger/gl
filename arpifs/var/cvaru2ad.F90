SUBROUTINE CVARU2AD

!**** *CVARU2AD*    - TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM T, ln Ps TO P

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU2AD*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARU2AD* - convert T, ln(Ps) to mass field P

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*
!      ORIGINAL 07:06:93

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP    , ONLY : YRMP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZSPTG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSPSPG (YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSPG(YRDIMV%NFLEVG,YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sigamad.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NPSP=>YRMP%NPSP, NSPEC2V=>YRMP%NSPEC2V)
IF (LHOOK) CALL DR_HOOK('CVARU2AD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    TRANSPOSE TEMPERATURE AND PRESSURE TO VERTICAL COLUMNS
!           ------------------------------------------------------

IF (NPSP==1) ZSP=JB_STRUCT%JB_DATA%SPJB%SP
CALL TRMTOS(PSPT =JB_STRUCT%JB_DATA%SPJB%T,PSPSP =ZSP,&
 &          PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

ZSPG(:,:) = ZSPTG(:,:)
ZSPTG(:,:) = 0.0_JPRB
ZSPSPG(:) = 0.0_JPRB
CALL SIGAMAD(1,NFLEVG,ZSPG,ZSPTG,ZSPSPG,NSPEC2V,NFLEVG)

!*    3.    TRANSPOSE TEMPERATURE AND PRESSURE BACK TO LEVEL STRUCTURE
!           ----------------------------------------------------------

CALL TRSTOM(PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 &          PSPT =JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP)
IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP=ZSP

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2AD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CVARU2AD
