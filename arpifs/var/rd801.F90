SUBROUTINE RD801(YDGEOMETRY,YDGFL,YDGFL5)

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
!      P.Smolikova  : 02-09-30 - Interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K.Yessad      Sep 2010  - Organigramme simplification
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSP    , ONLY : SPA3
USE YOMCT0   , ONLY : LELAM
USE YOMSP5   , ONLY : SPA5
USE YOMSPJB  , ONLY : BACKGROUND
USE YOMVAR   , ONLY : LTRREF
USE YOMLUN   , ONLY : NULOUT
USE YOMVRTLX , ONLY : L801TL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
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
  CALL ABOR1('CODE IS BROKEN BECAUSE SPA7 NO LONGER EXISTS')
!!  CALL SUSPEC(YDGFL,YDGFL5,BACKGROUND%SP,KFILE=2 )
ELSE
  WRITE(NULOUT,*) 'RD801:reading the ICMSHINIT file into spa5 (LTRREF=.T.)'
  WRITE(NULOUT,*) '      and adding spa5=spa5+spa3=forecast+perturb'
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDGFL5,SPA5,KFILE=0)
  IF(L801TL) THEN
    CALL ADD3TO5(YDGEOMETRY%YRMP)
    CALL SUSPE0(YDGEOMETRY)
    IF (LELAM) SPA3%SP1D(1:YDGEOMETRY%YRDIMV%NFLEVL,1:2)=0.0_JPRB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RD801',1,ZHOOK_HANDLE)
END SUBROUTINE RD801
