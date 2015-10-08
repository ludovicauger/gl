SUBROUTINE SUSTADLR(YDDIMV)

! SUSTADLR:
!  Does diagnostics on standard atmosphere, for Wood and Staniforth deep-layer
!   equations:
!  In particuliar, we want to compare:
!  - "presim" with "prehyd" for a standard profile, in order to have an idea
!    of the departure "presim-prehyd", especially at the bottom.
!  - the radius, for a standard profile, and compare G(r-a) with the
!    standard atmosphere geopotential height.
!  Additionally, stores log(presim/prehyd) for a standard profile.

! Purpose
! -------
!   See above, and also comments in GNHDLR. 

! Interface
! ---------

! Externals
! ---------

! Method
! ------

! Reference
! ---------
!        ECMWF Research Department documentation of the IFS
!        ARPEGE documentation (IDEUL)
!        Wood and Staniforth, 2003 (in QJRMS)

! Author
! ------
!   K. Yessad (METEO-FRANCE/CNRM/GMAP). March 2008 

! Modifications
! -------------
!  K. Yessad (March 2009): fix a bug for LRWSDLG=T
!  T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!  K. Yessad (July 2014): Move some variables.
!  O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!---------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMLUN   , ONLY : NULOUT
USE YOMVERT  , ONLY : YRVAB
USE YOMDYNA  , ONLY : LRWSDLR, LRWSDLG
USE YOMSTA   , ONLY : YRSTA
USE YOMSTADLR, ONLY : YRSTADLR
USE YOMDYNCORE,ONLY : LDYNCORE
USE YOMCST   , ONLY : RA
USE PAR_RDLR , ONLY : JP_DIMR, JP_RSAF, JP_RSAH, JP_ASRF, JP_ASRH

! -----------------------------------------------------------------------------

IMPLICIT NONE

! -----------------------------------------------------------------------------

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZSTPDEP(1,YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTSP(1)
REAL(KIND=JPRB) :: ZSTPRESIMH(0:YDDIMV%NFLEVG),ZSTPREHYDH(0:YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTPRESIMF(YDDIMV%NFLEVG),ZSTPREHYDF(YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTZF(YDDIMV%NFLEVG),ZSTZH(0:YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRDLR(1,0:YDDIMV%NFLEVG,JP_DIMR)

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "susta_conv_prhs.intfb.h"
#include "susta_conv_prhs_dyncore.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSTADLR',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & STPRE=>YRSTA%STPRE, STPREH=>YRSTA%STPREH, STZ=>YRSTA%STZ)

! -----------------------------------------------------------------------------

IF (.NOT.LRWSDLR) CALL ABOR1(' SUSTADLR should not be called if LRWSDLR=F!')

! * compute standard pressures.
IF (LDYNCORE) THEN
  ! designed for small planet experiments.
  ZSTSP(1)=LOG(STPREH(NFLEVG))
  CALL SUSTA_CONV_PRHS_DYNCORE(YDDIMV,ZSTSP,ZRDLR,&
   & ZSTPREHYDF,ZSTPREHYDH,ZSTPRESIMF,ZSTPRESIMH)
ELSE
  ! designed for real planet experiments only.
  ZSTPDEP(1,1:NFLEVG)=0.0_JPRB
  ZSTSP(1)=LOG(STPREH(NFLEVG))
  CALL SUSTA_CONV_PRHS(YDDIMV,ZSTPDEP,ZSTSP,ZRDLR,&
   & ZSTPREHYDF,ZSTPREHYDH,ZSTPRESIMF,ZSTPRESIMH)
ENDIF

! * allocate and fill STPREHYD.. and STPRESIM.. arrays, used in routine SUVERTDLR.
ALLOCATE(YRSTADLR%STPREHYDF(NFLEVG))
ALLOCATE(YRSTADLR%STPREHYDH(0:NFLEVG))
ALLOCATE(YRSTADLR%STPRESIMF(NFLEVG))
ALLOCATE(YRSTADLR%STPRESIMH(0:NFLEVG))
YRSTADLR%STPREHYDF(:)=ZSTPREHYDF(:)
YRSTADLR%STPREHYDH(:)=ZSTPREHYDH(:)
YRSTADLR%STPRESIMF(:)=ZSTPRESIMF(:)
YRSTADLR%STPRESIMH(:)=ZSTPRESIMH(:)

! * allocate and fill RCORPDF and RCORPDH.
ALLOCATE(YRSTADLR%RCORPDF(NFLEVG))
DO JLEV=1,NFLEVG
  YRSTADLR%RCORPDF(JLEV)=LOG(ZSTPRESIMF(JLEV)/ZSTPREHYDF(JLEV))
ENDDO
ALLOCATE(YRSTADLR%RCORPDH(0:NFLEVG))
DO JLEV=1,NFLEVG
  YRSTADLR%RCORPDH(JLEV)=LOG(ZSTPRESIMH(JLEV)/ZSTPREHYDH(JLEV))
ENDDO
IF (ZSTPREHYDH(0) < YRVAB%TOPPRES) THEN
  IF (LRWSDLG) THEN
    YRSTADLR%RCORPDH(0)=4._JPRB*LOG(ZRDLR(1,0,JP_RSAH))
  ELSE
    YRSTADLR%RCORPDH(0)=2._JPRB*LOG(ZRDLR(1,0,JP_RSAH))
  ENDIF
ELSE
  YRSTADLR%RCORPDH(0)=LOG(ZSTPRESIMH(0)/ZSTPREHYDH(0))
ENDIF

! * compute "Gz".
DO JLEV=1,NFLEVG
  ZSTZF(JLEV)=RA*(ZRDLR(1,JLEV,JP_RSAF)-1.0_JPRB)
ENDDO
DO JLEV=0,NFLEVG
  ZSTZH(JLEV)=RA*(ZRDLR(1,JLEV,JP_RSAH)-1.0_JPRB)
ENDDO

! * printings.
IF (NPRINTLEV >= 1) THEN

  WRITE(NULOUT,*)
  WRITE(NULOUT,FMT='('' SUSTADLR OUTPUT '')')
  WRITE(NULOUT,*)

  WRITE(NULOUT,FMT='('' FULL LEVELS '')')
  WRITE(NULOUT,FMT='(1X,''JLEV'',1X,&
   & 1X,''    STPRE    '',&
   & 1X,''  REC PREHYD '',&
   & 1X,''  MVC PRESIM '',&
   & 1X,''    HEIGHT   '',&
   & 1X,''    (r-a)    '')')
  DO JLEV=1,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,5(1X,F13.4))')&
     & JLEV,STPRE(JLEV),ZSTPREHYDF(JLEV),ZSTPRESIMF(JLEV),STZ(JLEV),ZSTZF(JLEV)
  ENDDO
  WRITE(NULOUT,*)

  WRITE(NULOUT,FMT='('' HALF LEVELS '')')
  WRITE(NULOUT,FMT='(1X,''JLEV'',1X,&
   & 1X,''    STPREH   '',&
   & 1X,''  REC PREHYD '',&
   & 1X,''  MVC PRESIM '',&
   & 1X,''    (r-a)    '')')
  DO JLEV=0,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,4(1X,F13.4))')&
     & JLEV,STPREH(JLEV),ZSTPREHYDH(JLEV),ZSTPRESIMH(JLEV),ZSTZH(JLEV)
  ENDDO
  WRITE(NULOUT,*)
  WRITE(NULOUT,'(A,F13.4,A,F13.4)') ' STPREH(NFLEVG)=',STPREH(NFLEVG),&
   & ' ,MVC PRESIM SURF=',ZSTPRESIMH(NFLEVG)
  WRITE(NULOUT,*)

  WRITE(NULOUT,FMT='('' (r/a) AND (a/r) '')')
  WRITE(NULOUT,FMT='(1X,''JLEV'',1X,&
   & 1X,'' (r/a) full lev '',&
   & 1X,'' (r/a) half lev '',&
   & 1X,'' (a/r) full lev '',&
   & 1X,'' (a/r) half lev '')')
  DO JLEV=1,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,4(1X,F16.10))') JLEV,&
     & ZRDLR(1,JLEV,JP_RSAF),ZRDLR(1,JLEV,JP_RSAH),&
     & ZRDLR(1,JLEV,JP_ASRF),ZRDLR(1,JLEV,JP_ASRH)
  ENDDO
  WRITE(NULOUT,*)

ENDIF

! -----------------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSTADLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUSTADLR

