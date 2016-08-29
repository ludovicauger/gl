SUBROUTINE SUSTADLR(YDGEOMETRY)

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
! End Modifications
!---------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMLUN   , ONLY : NULOUT
USE YOMDYNA  , ONLY : LRWSDLR, LRWSDLG
USE YOMDYNCORE,ONLY : LDYNCORE
USE YOMCST   , ONLY : RA
USE YOMVERT  , ONLY : TOPPRES
USE PAR_RDLR , ONLY : JP_DIMR, JP_RSAF, JP_RSAH, JP_ASRF, JP_ASRH

! -----------------------------------------------------------------------------

IMPLICIT NONE

! -----------------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZSTPDEP(1,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTSP(1)
REAL(KIND=JPRB) :: ZSTPRESIMH(0:YDGEOMETRY%YRDIMV%NFLEVG),ZSTPREHYDH(0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTPRESIMF(YDGEOMETRY%YRDIMV%NFLEVG),ZSTPREHYDF(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSTZF(YDGEOMETRY%YRDIMV%NFLEVG),ZSTZH(0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRDLR(1,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR)

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "susta_conv_prhs.intfb.h"
#include "susta_conv_prhs_dyncore.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSTADLR',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, &
 & YDLAP=>YDGEOMETRY%YRLAP,YDCSGLEG=>YDGEOMETRY%YRCSGLEG,YDVSPLIP=>YDGEOMETRY%YRVSPLIP,YDVSLETA=>YDGEOMETRY%YRVSLETA, &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,YDGSGEOM=>YDGEOMETRY%YRGSGEOM, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & STPRE=>YDSTA%STPRE, &
 & STPREH=>YDSTA%STPREH, STZ=>YDSTA%STZ,YDDIMV=>YDGEOMETRY%YRDIMV)
! -----------------------------------------------------------------------------

IF (.NOT.LRWSDLR) CALL ABOR1(' SUSTADLR should not be called if LRWSDLR=F!')

! * compute standard pressures.
IF (LDYNCORE) THEN
  ! designed for small planet experiments.
  ZSTSP(1)=LOG(STPREH(NFLEVG))
  CALL SUSTA_CONV_PRHS_DYNCORE(YDGEOMETRY,ZSTSP,ZRDLR,&
   & ZSTPREHYDF,ZSTPREHYDH,ZSTPRESIMF,ZSTPRESIMH)
ELSE
  ! designed for real planet experiments only.
  ZSTPDEP(1,1:NFLEVG)=0.0_JPRB
  ZSTSP(1)=LOG(STPREH(NFLEVG))
  CALL SUSTA_CONV_PRHS(YDGEOMETRY,ZSTPDEP,ZSTSP,ZRDLR,&
   & ZSTPREHYDF,ZSTPREHYDH,ZSTPRESIMF,ZSTPRESIMH)
ENDIF

! * allocate and fill STPREHYD.. and STPRESIM.. arrays, used in routine SUVERTDLR.
ALLOCATE(YDSTADLR%STPREHYDF(NFLEVG))
ALLOCATE(YDSTADLR%STPREHYDH(0:NFLEVG))
ALLOCATE(YDSTADLR%STPRESIMF(NFLEVG))
ALLOCATE(YDSTADLR%STPRESIMH(0:NFLEVG))
YDSTADLR%STPREHYDF(:)=ZSTPREHYDF(:)
YDSTADLR%STPREHYDH(:)=ZSTPREHYDH(:)
YDSTADLR%STPRESIMF(:)=ZSTPRESIMF(:)
YDSTADLR%STPRESIMH(:)=ZSTPRESIMH(:)

! * allocate and fill RCORPDF and RCORPDH.
ALLOCATE(YDSTADLR%RCORPDF(NFLEVG))
DO JLEV=1,NFLEVG
  YDSTADLR%RCORPDF(JLEV)=LOG(ZSTPRESIMF(JLEV)/ZSTPREHYDF(JLEV))
ENDDO
ALLOCATE(YDSTADLR%RCORPDH(0:NFLEVG))
DO JLEV=1,NFLEVG
  YDSTADLR%RCORPDH(JLEV)=LOG(ZSTPRESIMH(JLEV)/ZSTPREHYDH(JLEV))
ENDDO
IF (ZSTPREHYDH(0) < TOPPRES) THEN
  IF (LRWSDLG) THEN
    YDSTADLR%RCORPDH(0)=4._JPRB*LOG(ZRDLR(1,0,JP_RSAH))
  ELSE
    YDSTADLR%RCORPDH(0)=2._JPRB*LOG(ZRDLR(1,0,JP_RSAH))
  ENDIF
ELSE
  YDSTADLR%RCORPDH(0)=LOG(ZSTPRESIMH(0)/ZSTPREHYDH(0))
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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSTADLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUSTADLR

