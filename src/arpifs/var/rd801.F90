SUBROUTINE RD801(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,YDSP)

!**** *RD801*  - reads in the inputs for sensitivity job 801

!     Purpose.
!     --------
!     Read in the input files for sensitivity analysis

!**   Interface.
!     ----------
!        *CALL* *RD801

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Florence Rabier  *ECMWF*
!      Original : 93-10-12

!     Modifications.
!     --------------
!      P.Smolikova   02-09-30 - Interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K.Yessad      Sep 2010  - Organigramme simplification
!      O.Marsden     Aug 2016  - Remove use of SPA3, replaced by new YDSP argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMDYN                 , ONLY : TDYN
USE YEMLBC_MODEL             , ONLY : TELBC_MODEL
USE YOMGFL                 , ONLY : TGFL
USE PARKIND1               , ONLY : JPRB, JPIM
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMCT0                 , ONLY : LELAM
USE YOMSP5                 , ONLY : SPA5
USE YOMSPJB                , ONLY : SPA7
USE YOMVAR                 , ONLY : LTRREF
USE YOMLUN                 , ONLY : NULOUT
USE YOMVRTLX               , ONLY : L801TL
USE SPECTRAL_FIELDS_MOD    , ONLY : SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY !! INOUT for call to SUSPEC
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(TDYN)          ,INTENT(INOUT) :: YDDYN
TYPE(TELBC_MODEL)       ,INTENT(INOUT) :: YDML_LBC
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "add3to5.intfb.h"
#include "suspec.intfb.h"
#include "suspe0.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RD801',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    READ ACCORDING TO LTRREF THE INPUT FILES
!              ----------------------------------------

IF (LTRREF) THEN
  WRITE(NULOUT,*) 'RD801:reading the ICMRF file into background%sp (LTRREF=.T.)'
! CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS')
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,SPA7,KFILE=2)
ELSE
  WRITE(NULOUT,*) 'RD801:reading the ICMSHINIT file into spa5 (LTRREF=.T.)'
  WRITE(NULOUT,*) '      and adding spa5=spa5+spa3=forecast+perturb'
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,SPA5,KFILE=0)
  IF(L801TL) THEN
    CALL ADD3TO5(YDGEOMETRY%YRMP,YDML_GCONF,YDSP)
    CALL SUSPE0(YDGEOMETRY,YDML_GCONF%YRDIMF,YDSP)
    IF (LELAM) YDSP%SP1D(1:YDGEOMETRY%YRDIMV%NFLEVL,1:2)=0.0_JPRB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RD801',1,ZHOOK_HANDLE)
END SUBROUTINE RD801
