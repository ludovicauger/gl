SUBROUTINE SUPRECOV(KPRT,LDSIG,PSIG,LDINTP,PVI,PRESS,KNBP,KLV100)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : VBH      ,VAH      ,VP00

#ifdef DOC
!**** *SUPRECOV* - Prepare covariance preprocessing operators

!     Purpose. Prepare data for the error covariance model.
!     --------

!     Interface. CALL SUPRECOV(...)
!     ----------

!     Implicit arguments : model vertical geometry in commons
!     --------------------

!     Explicit arguments : In : KPRT   = diagnostics setups
!     -------------------- In : LDSIG  = to compute SIGAM hydrostatic bal matrix
!                         Out : PSIG(NFLEVG,NFLEVG+1) = SIGAM (T,ps)->P operator
!                          In : LDINTP = to compute internal postprocessing
!                                        vertical interpolation matrix
!                         Out : PVI(NFLEVG+1,KNBP) = vertical interpol matrix
!                          In : PRESS(KNBP) = pressures to interpolate from
!                          In : KNBP  = number of p levels to interpolate from
!                         Out : KLV100 = index of lowest level above 100hPa

!     Method.
!     -------
!     1. Fill (T,Ps)->P matrix using SIGAM operator if requested
!     2. Fill (old levels)->(new levels) interpolation matrix using
!               IFS internal postprocessing operator

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     -------- using plenty of Erik Andersson's code from SUNSFCE

!     Modifications :
!     ---------------
!     96-03-19 F.Bouttier : write original
!     96-05-05 L.Isaksen  : Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!        Arguments
INTEGER_M, INTENT(IN)  :: KPRT,KNBP
LOGICAL, INTENT(IN)  :: LDSIG,LDINTP
REAL_B,    INTENT(IN)  :: PRESS(KNBP)
REAL_B,    INTENT(OUT) :: PSIG(NFLEVG,NFLEVG+1),PVI(NFLEVG+1,KNBP)
INTEGER_M, INTENT(OUT) :: KLV100

!       Specific data for (T,Ps)->(P) conversion
REAL_B :: ZSP1(NFLEVG),ZSP2(NFLEVG),ZSPS1(1)

!       Specific data to use internal post-processing for interpolation
REAL_B :: ZPPP(KNBP,NFLEVG+1)
REAL_B :: ZPRSHI(KNBP,0:KNBP), ZPRSFI(KNBP,KNBP)
REAL_B :: ZPXP(KNBP,0:KNBP,NPPM), ZPXPD(KNBP,0:KNBP,NPPM)
REAL_B :: ZVAL(KNBP,0:KNBP), ZVALO(KNBP,NFLEVG+1)
REAL_B :: ZPRESF(NFLEVG+1),ZPRESH(0:NFLEVG+1)
INTEGER_M :: ILEVB(KNBP,NFLEVG+1,NPPM)
LOGICAL LLBELO(KNBP,NFLEVG+1),   LLBLOW(NFLEVG+1),&
        &LLBELS(KNBP,NFLEVG+1),   LLBLES(NFLEVG+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J1, J2, JLEV


!     -----------------------------------------------------------------

!              1. Prepare the matrix of operator SIGAM

IF(LDSIG)THEN
  WRITE(NULOUT,*) '   Initializing SIGAM operator matrix'
  DO J2=1,NFLEVG
    ZSP1(:)=_ZERO_
    ZSP1(J2)=_ONE_
    ZSPS1(1)=0._JPRB
    CALL SIGAM(1,NFLEVG,ZSP2,ZSP1,ZSPS1,1)
    PSIG(:,J2)=ZSP2(:)
  ENDDO
  ZSP1(:)=_ZERO_
  ZSPS1(1)=1._JPRB
  CALL SIGAM(1,NFLEVG,ZSP2,ZSP1,ZSPS1,1)
  PSIG(:,NFLEVG+1)=ZSP2(:)
  IF(KPRT >= 2)THEN
    WRITE(NULOUT,*) ' SUPRECOV: SIGAM MATRIX '
    DO J1=1,NFLEVG
      WRITE(NULOUT,*) J1
      WRITE(NULOUT,'(17(1X,F8.0))') (PSIG(J1,J2),J2=1,NFLEVG+1)
    ENDDO
  ENDIF
ENDIF

!              2. Prepare the matrix of operator PPINTP

IF(LDINTP)THEN
  WRITE(NULOUT,*) '   Initializing PPINTP operator matrix'
!       Define full and half level pressures
  DO JLEV=1,KNBP
    ZPRSFI(:,JLEV) = PRESS(JLEV)
  ENDDO
  DO JLEV=1,KNBP-1
    ZPRSHI(:,JLEV) = _HALF_*(ZPRSFI(:,JLEV)+ZPRSFI(:,JLEV+1))
  ENDDO
  ZPRSHI(:,0) = ZPRSFI(:,1) + _HALF_*(ZPRSFI(:,1)-ZPRSFI(:,2))
  ZPRSHI(:,KNBP) = ZPRSFI(:,KNBP) +_HALF_*(ZPRSFI(:,KNBP)-ZPRSFI(:,KNBP-1))
!       Prepare post-processing on standard levels
  CALL PPINIT(KNBP,1,KNBP,KNBP,ZPRSHI,ZPRSFI,ZPXP,ZPXPD)
  ZPRESH(NFLEVG)=VP00
  CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
  ZPRESF(NFLEVG+1)=VP00
  DO JLEV=1,NFLEVG+1
    ZPPP(:,JLEV) = ZPRESF(JLEV)
  ENDDO
  CALL PPFLEV(KNBP,1,KNBP,KNBP,NFLEVG+1,ZPPP,ZPRSHI,ZPRSFI,&
   &ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
!       Set LLBLOW=.FALSE. so that extrapolation takes place
  LLBLOW(:)=.FALSE.

!       Fill the vertical interpolation matrix
  ZVAL(:,:) = _ZERO_
  DO J1=1,KNBP
    ZVAL(J1,J1) = _ONE_
  ENDDO
  CALL PPINTP(KNBP,1,KNBP,KNBP,NFLEVG+1,1,ILEVB,2,&
   &LLBELO,LLBLOW,ZPPP,ZPXP,ZPXPD,ZVAL,ZVALO)
  IF(KPRT >= 2)THEN
    WRITE(NULOUT,*) ' SUPRECOV: VERTICAL INTERPOL MATRIX*100'
    DO J1=1,KNBP
      WRITE(NULOUT,'(1X,33I3)')&
       &J1,(NINT(ZVALO(J1,J2)*100._JPRB),J2=1,NFLEVG+1)
    ENDDO
  ENDIF
  DO JLEV=1,NFLEVG+1
    PVI(JLEV,:) = ZVALO(:,JLEV)
  ENDDO
ENDIF

!              3. Find lowest level above 100hPa

ZPRESH(NFLEVG)=VP00
CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
KLV100=0
DO JLEV=1,NFLEVG
  IF(ZPRESF(JLEV) < 100.E02_JPRB) KLV100=JLEV
ENDDO

RETURN
END SUBROUTINE SUPRECOV
