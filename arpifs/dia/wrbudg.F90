SUBROUTINE WRBUDG(YDDIM)

!**** *WRBUDG*  - writes out the 'budget values' of the model

!     Purpose.
!     --------
!     Write out the "budget values" of the model (GRIB code 128)

!**   Interface.
!     ----------
!        *CALL* *WRBUDG(...)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :      The momentum budget values
!        --------------------

!     Method.
!     -------
!        Routine looks odd especially the lenght of the real section
!        set to 296 but it is all done to make the record look the
!        same as it did in 'old' spectral model at ECMWF.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud *ECMWF*
!      Original : 93-08-15

!     Modifications.
!     --------------
!      P.Towers 23-04-03 - Added ISETFIELDCOUNTFDB logic
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : LFDBOP, LGRBOP    
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : YRRIP
USE YOMOPH0  , ONLY : LINC, NFDBREF, CFNGG
USE YOMANGM  , ONLY : X1APNH, X2APNH, X3APNH, X1BPNH,&
 & X2BPNH, X3BPNH, X1APSH, X2APSH, X3APSH, X1BPSH, X2BPSH, X3BPSH, XSP  
USE YOMMP0   , ONLY : MYPROC, NPROC
USE IOSTREAM_MIX, ONLY : NGRIB_HANDLE_BUDG
USE GRIB_API_INTERFACE, ONLY : IGRIB_CLONE, IGRIB_SET_VALUE,&
 & IGRIB_GET_MESSAGE_SIZE, IGRIB_GET_MESSAGE, IGRIB_RELEASE,&
 & JPKSIZE_T
USE MPL_MODULE
USE FDBSUBS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: JPLENR
INTEGER(KIND=JPIM) :: JPMAXFL

PARAMETER(JPMAXFL=10,JPLENR=296)

CHARACTER :: CLREPR*4, CLTYPE*3
CHARACTER :: CLPAR*3,CLEVEL*4
INTEGER(KIND=JPIM) :: IGRIB(1501)
REAL(KIND=JPRB) :: ZRDAT(JPLENR),ZBUF(JPLENR*NPROC)
CHARACTER :: CLFNGG*30, CLMODE*1

INTEGER(KIND=JPIM) :: IHANDLE, IANG, IWORD, IERR, IGRIBCD, ILEV,&
 & IINC, ILENRE, ISTAT, IUGG, IBOT, ITOP, J, JROC
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC)
INTEGER(KIND=JPKSIZE_T) :: IBYTE
LOGICAL :: LLGRAD
REAL(KIND=JPRB) :: ZX1NH, ZX1SH, ZX2NH, ZX2SH, ZX3NH, ZX3SH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "grib_code_message.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRBUDG',0,ZHOOK_HANDLE)
ASSOCIATE(TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

!*       1.1   COMPUTE HEMISPREIC AND GLOBAL ANG.MOMENTUM TERMS

#ifdef GRIB_API_1
WRITE(NULOUT,*)'Warning: not converted back to GRIB_API_1'
#else
ZX1NH = X1APNH+X1BPNH
ZX2NH = X2APNH+X2BPNH
ZX3NH = X3APNH+X3BPNH
ZX1SH = X1APSH+X1BPSH
ZX2SH = X2APSH+X2BPSH
ZX3SH = X3APSH+X3BPSH

!     ------------------------------------------------------------------

!*       2.    PREPARE FOR PSEUDO GRIB CODING.
!              -------------------------------

ILENRE=JPLENR
DO J=1,ILENRE
  ZRDAT(J) = 0.0_JPRB
ENDDO
IANG=ILENRE-17
ZRDAT(IANG+0 ) = ZX1NH
ZRDAT(IANG+1 ) = ZX1SH
ZRDAT(IANG+2 ) = ZX2NH
ZRDAT(IANG+3 ) = ZX2SH
ZRDAT(IANG+4 ) = ZX3NH
ZRDAT(IANG+5 ) = ZX3SH
ZRDAT(IANG+6 ) = X1APNH
ZRDAT(IANG+7 ) = X1APSH
ZRDAT(IANG+8 ) = X1BPNH
ZRDAT(IANG+9 ) = X1BPSH
ZRDAT(IANG+10) = X2APNH
ZRDAT(IANG+11) = X2APSH
ZRDAT(IANG+12) = X2BPNH
ZRDAT(IANG+13) = X2BPSH
ZRDAT(IANG+14) = X3APNH
ZRDAT(IANG+15) = X3APSH
ZRDAT(IANG+16) = X3BPNH
ZRDAT(IANG+17) = X3BPSH
ZRDAT(ILENRE-29) = XSP

!     ------------------------------------------------------------------

!*       3.    MESSAGE PASSING
!              ---------------

IF (NPROC > 1) THEN
  IRECVCOUNTS(:)=JPLENR
  CALL GSTATS(612,0)
  CALL MPL_GATHERV(ZRDAT,KROOT=1,&
   & PRECVBUF=ZBUF,KRECVCOUNTS=IRECVCOUNTS,&
   & CDSTRING='WRBUDG:')  
  CALL GSTATS(612,1)
  IF(MYPROC == 1) THEN
    DO JROC=1,NPROC-1
      ZRDAT(:) = ZRDAT(:)+ZBUF((JROC-1)*JPLENR+1:JROC*JPLENR)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    CODE IN PSEUDO-GRIB
!              -------------------

IF (MYPROC == 1) THEN
  CALL IGRIB_CLONE(NGRIB_HANDLE_BUDG,IHANDLE)

  IGRIBCD=128
  ILEV = 0
  CLREPR = 'BUDG'
  CLTYPE = 'SFC'
  LLGRAD = .FALSE.
  IBOT = -1
  ITOP = -1
  CALL GRIB_CODE_MESSAGE(YDDIM,IHANDLE,IGRIBCD,ILEV,CLREPR,CLTYPE, &
    & LLGRAD,ITOP,IBOT)

  CALL IGRIB_SET_VALUE(IHANDLE,'numberOfFloats',JPLENR)
  CALL IGRIB_SET_VALUE(IHANDLE,'floatVal',ZRDAT)
  CALL IGRIB_GET_MESSAGE_SIZE(IHANDLE,IBYTE)
  CALL IGRIB_GET_MESSAGE(IHANDLE,IGRIB)
  CALL IGRIB_RELEASE(IHANDLE)
  IWORD = (IBYTE+NINTLEN-1)/NINTLEN

!     ------------------------------------------------------------------

!*       4.    WRITE OUT.
!              ----------

  IF(LGRBOP) THEN
    IF(LFDBOP) THEN
      WRITE(CLPAR,'(I3.3)') IGRIBCD
      ISTAT = ISETVALFDBSUBS(NFDBREF,'parameter',CLPAR)
      WRITE(CLEVEL,'(I4.4)') ILEV
      ISTAT = ISETVALFDBSUBS(NFDBREF,'level',CLEVEL)
      ISTAT = ISETFIELDCOUNTFDBSUBS(NFDBREF,1,1)
      IF(ISTAT /= 0) THEN
        WRITE(NULERR,'(A,I4)') ' ISETFIELDCOUNTFDB RETURNS ',ISTAT
        CALL ABOR1('WRBUDG: ISETFIELDCOUNTFDB')
      ENDIF
      ISTAT = IWRITEFDBSUBS(NFDBREF,IGRIB,IWORD)
      IF(ISTAT /= 0) THEN
        WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
        CALL ABOR1('WRBUDG')
      ENDIF
    ELSE
      CLMODE = 'w'
      IGRIBCD = IGRIBCD
      IF (LINC) THEN
        IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
      ELSE
        IINC = NSTEP
      ENDIF
      IF (NSTEP < 0) THEN
        WRITE(CLFNGG,'(A5,A4,I5.4,A,I3.3)')CFNGG(1:5),CFNGG(6:9),NSTEP,'.',IGRIBCD
      ELSE
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6,A,I3.3)')CFNGG(1:5),CFNGG(6:9),IINC,'.',IGRIBCD
      ENDIF
      CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
      IF( IERR /= 0 )THEN
        CALL ABOR1(' WRBUDG: ERROR ON PBOPEN CALL')
      ENDIF
      CALL PBWRITE(IUGG,IGRIB,IWORD*NINTLEN,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1(' WRBUDG: ERROR ON PBWRITE CALL')
      ENDIF
      CALL PBCLOSE(IUGG,IERR)
      IF( IERR /= 0 )THEN
        CALL ABOR1(' WRBUDG: ERROR ON PBCLOSE CALL')
      ENDIF
    ENDIF
  ENDIF

ENDIF

X1APNH = 0.0_JPRB
X2APNH = 0.0_JPRB
X3APNH = 0.0_JPRB
X1BPNH = 0.0_JPRB
X2BPNH = 0.0_JPRB
X3BPNH = 0.0_JPRB
X1APSH = 0.0_JPRB
X2APSH = 0.0_JPRB
X3APSH = 0.0_JPRB
X1BPSH = 0.0_JPRB
X2BPSH = 0.0_JPRB
X3BPSH = 0.0_JPRB
XSP    = 0.0_JPRB
#endif

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRBUDG',1,ZHOOK_HANDLE)
END SUBROUTINE WRBUDG
