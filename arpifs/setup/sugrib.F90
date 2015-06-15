SUBROUTINE SUGRIB(YDSURF)

!**** *SUGRIB* - Routine to intitialize parameters for GRIB coding

!     Purpose.
!     --------
!         Set up parameters for GRIB coding including GRIB codes
!     for all parameters.

!**   Interface.
!     ----------
!        *CALL* *SUGRIB*

!        Explicit arguments :  None.
!        --------------------

!     Method.  
!     -------  

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-01

!     Modifications.
!     --------------
!      Modified : 01-05-31 D.Richardson - ECMWF local use 18
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 09-03-2005 R. Buizza - Change GRIB header for VAREPS
!      K. Yessad (Jan 2010): remove useless variables.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      M.Leutbecher  28-Mar-2011 correction for VAREPS
!      G. Radnoti    20-Nov-2012 NWINOFF window offset for long window 4DVAR
!      R. El Khatib 27-Apr-2015 systematic inquiry of the surface
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMPHY   , ONLY : YRPHY
USE YOEPHY   , ONLY : YREPHY
USE YOM_GRIB_CODES,ONLY : NGRBMX2T,NGRBMN2T,NGRB10FG,NGRBMXTPR,NGRBMNTPR
USE YOMGRIB  , ONLY : &
 & NSTEPLPP ,NLOCGRB  ,&
 & NTOTENS  ,NENSFNB  ,NWINOFF, NWINOFF_4V, NSMAXNP  ,NBITSSH  ,&
 & NJDIAG   ,NJDOMAI  ,NJITER   ,&
 & NSTREAM  ,&
 & NSYSTEM  ,NMETHOD  ,NREFERENCE, NCONSENSUS  ,NDWD  ,NMFR      ,&
 & NNCEP    ,NUKM     ,NLEG, NSFLEVS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM) :: JC,JV,II,ITOP,IBOT
REAL(KIND=JPRB) :: ZRDAT(YDSURF%YSP_SBD%NLEVS),ZRDAW(YDSURF%YSP_SBD%NLEVS)
REAL(KIND=JPRB) :: ZBOT,ZTOP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "surf_inq.h"

#include "namgrib.nam.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIB',0,ZHOOK_HANDLE)
ASSOCIATE(NSMAX=>YRDIM%NSMAX,YSP_SBD=>YDSURF%YSP_SBD, YSP_SB=>YDSURF%YSP_SB, &
  & LRAY=>YRPHY%LRAY, LRAYFM15=>YRPHY%LRAYFM15)
!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------

NLOCGRB=1
NENSFNB=0
NTOTENS=0
NWINOFF=0
NWINOFF_4V=0
NSTREAM=0
NSYSTEM=0
NMETHOD=1
NREFERENCE=20000101
NCONSENSUS=0
NDWD=0
NMFR=0
NNCEP=0
NUKM=0
NBITSSH=16
NJDIAG =99
NJDOMAI=99
NJITER=0
NLEG=1

IF(NSMAX >= 213) THEN
  NSMAXNP=20
ELSE
  NSMAXNP=MIN(10,NSMAX)
ENDIF
CALL POSNAM(NULNAM,'NAMGRIB')
READ(NULNAM,NAMGRIB)
NSMAXNP=MIN(NSMAXNP,NSMAX)

!*       0.1  CHECK STREAM IS RECOGNIZED
!             --------------------------

WRITE(NULOUT,'(''SUGRIB: NLOCGRB ='',2I6)') NLOCGRB,NSTREAM

IF(NSTREAM == 0) THEN
  IF(NLOCGRB == 7) THEN !Sensitivity data
    NSTREAM = 1036 ! Sensitivity forecast
  ELSEIF(NLOCGRB == 9) THEN !Singular vectors and ensemble perturbations
    NSTREAM = 1035 ! Ensemble prediction system
  ELSEIF ( NLOCGRB == 15) THEN ! Seasonal forecast data
    NSTREAM = 1090 ! Seasonal forecast
  ELSEIF ( NLOCGRB == 23) THEN !Coupled atmospheric, wave and ocean means (HC)
    NSTREAM = 1200 ! Real-time Monthly forecast
  ELSEIF ( NLOCGRB == 26) THEN !MARS labelling or ensemble forecast data (HC)
    IF(NTOTENS == 0) THEN
      NSTREAM=1024 ! Daily archive hindcast
    ELSE
      NSTREAM=1039 ! Ensemble forecast hindcasts
    ENDIF
  ELSEIF ( NLOCGRB == 27 .OR. NLOCGRB == 30 ) THEN !VarEPS
    IF(NREFERENCE > 0 ) THEN
       NSTREAM=1033 ! Ensemble prediction system hindcast
    ELSE
       NSTREAM=1035 ! Ensemble prediction system
    ENDIF
  ELSEIF ( NLOCGRB == 18) THEN ! Multi-analysis ensemble data
    NSTREAM = 1037 ! Multianalysis ensemble data
  ELSE
    IF(NTOTENS == 0) THEN
      NSTREAM=1025 ! Atmospheric model
    ELSE
      NSTREAM=1035 ! Ensemble prediction system
    ENDIF
  ENDIF
ENDIF
WRITE(NULOUT,'(''SUGRIB: OUTPUT STREAM SET TO '',I6)') NSTREAM

!     ------------------------------------------------------------------
ALLOCATE(NSFLEVS(YSP_SBD%NLEVS*YSP_SBD%NUMFLDS,3))
CALL SURF_INQ(YREPHY%YSURF,PRDAT=ZRDAT,PRDAW=ZRDAW)

II=0
DO JC=1,YSP_SBD%NLEVS
  IF(JC == 1) THEN
    ZBOT     = SUM(ZRDAT(1:JC))
    ZTOP     = ZBOT-ZRDAT(JC)
  ELSE
    ZBOT     = SUM(ZRDAW(1:JC))
    ZTOP     = ZBOT-ZRDAW(JC)
  ENDIF
  ITOP     = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
  IBOT     = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
  DO JV=1,YSP_SBD%NUMFLDS
    II=II+1
    NSFLEVS(II,1) = YSP_SB%YSB(JV)%IGRBCODE(JC)
    NSFLEVS(II,2) = IBOT
    NSFLEVS(II,3) = ITOP
  ENDDO
ENDDO



!     ------------------------------------------------------------------


!*       3.    SET TIME OF PREVIOUS P.P. TO 0 FOR GRIB CODES.
!              --------------------------------------------------

NSTEPLPP(:,2) = 0
NSTEPLPP(1,1) = NGRBMX2T
NSTEPLPP(2,1) = NGRBMN2T
NSTEPLPP(3,1) = NGRB10FG
NSTEPLPP(4,1) = NGRBMXTPR
NSTEPLPP(5,1) = NGRBMNTPR

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIB
