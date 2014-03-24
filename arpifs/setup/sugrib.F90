SUBROUTINE SUGRIB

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMCT0   , ONLY : NCONF
USE YOMGRIB  , ONLY : JPN3SP   ,JPN2SP   ,&
 & NGRBS3   ,NGRBS2   ,NSTEPLPP ,NLOCGRB  ,&
 & NTOTENS  ,NENSFNB  ,NWINOFF, NWINOFF_4V, NSMAXNP  ,NBITSSH  ,&
 & NJDIAG   ,NJDOMAI  ,NJITER   ,NGRBZ    ,NGRBT    ,&
 & NGRBQ    ,NGRBVO   ,NGRBLNSP ,NGRBD    ,NSTREAM  ,&
 & NSYSTEM  ,NMETHOD  ,NREFERENCE, NCONSENSUS  ,NDWD  ,NMFR      ,&
 & NNCEP    ,NUKM     ,NLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namgrib.nam.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NSMAX=>YRDIM%NSMAX)
IF (LHOOK) CALL DR_HOOK('SUGRIB',0,ZHOOK_HANDLE)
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

!     ------------------------------------------------------------------

!*       2.    SET UP GRIB FIELD CODES.
!              ------------------------

!*       2.1   SPECTRAL FIELDS.

DO J=0,JPN3SP
  NGRBS3(J)=0
ENDDO
NGRBS3(1)=NGRBVO
NGRBS3(2)=NGRBD
NGRBS3(3)=NGRBT
NGRBS3(4)=NGRBQ
DO J=0,JPN2SP
  NGRBS2(J)=0
ENDDO
IF(NCONF == 201.OR.NCONF == 421.OR.NCONF == 521) THEN
  NGRBS2(1)=NGRBZ
ELSE
  NGRBS2(1)=NGRBLNSP
ENDIF

!     ------------------------------------------------------------------

!*       3.    SET TIME OF PREVIOUS P.P. TO 0 FOR ALL GRIB CODES.
!              --------------------------------------------------

NSTEPLPP(:)=0

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGRIB',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGRIB
