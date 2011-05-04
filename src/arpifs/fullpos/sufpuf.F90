SUBROUTINE SUFPUF

!**** *SUFPUF*   - Fills RFPMAT (filtering operator taking account of the
!                  mapping factor) when LNEWFPUF.

!     Purpose.
!     --------
!      fills RFPMAT with [ 1 + M (1-g)/g ]^-NEXPMFPSF,
!      where "f" is the filtering function (depending on the total
!      wavenumber "n" only) and g=f^(1/NEXPMFPSF).
!      When M=1 everywhere and NEXPMFPSF=1, one retrieves RFPMAT=f

!**   Interface.
!     ----------
!        *CALL* *SUFPUF

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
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
!        K. YESSAD (NOV 2010)

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NUMP     ,NSPEC
USE YOMDYN   , ONLY : GMR      ,LSTRHD
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPF   , ONLY : RFPMAT   ,RFPFIL   ,NEXPMFPSF
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : MYMS     ,NSE0L

!      ----------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZIN(0:NSMAX,0:NSMAX),ZOU(0:NSMAX,0:NSMAX)
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZEXPO
REAL(KIND=JPRB) :: ZFPFIL(0:NSMAX)
REAL(KIND=JPRB) :: ZDI(0:NSMAX),ZEI(0:NSMAX),ZES(0:NSMAX)
REAL(KIND=JPRB) :: ZOA(0:NSMAX,0:NSMAX),ZOB(0:NSMAX,0:NSMAX),ZOG(0:NSMAX,0:NSMAX)

INTEGER(KIND=JPIM) :: IM, IS0, ISE, IDIMAT, JN, JN2, JMLOC, J, JQ
INTEGER(KIND=JPIM) :: IOFF(NUMP+1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "suspgm.intfb.h"
#include "suhert.h"
#include "mxturhd.h"
#include "mxtrma.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPUF',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------
  
!*       1.    PRELIMINARY ACTIONS.
!              --------------------

WRITE(NULOUT,*) ' Entering SUFPUF'
call flush(nulout)

! indices for array RFPMAT.
IOFF(1)=0
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  IOFF(JMLOC+1)=IOFF(JMLOC)+(NSMAX+1-IM)**2
ENDDO

IDIMAT=2*(IOFF(NUMP+1)/2)+1
ALLOCATE(RFPMAT(IDIMAT,NFPDOM))
WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I12)") 'RFPMAT   ',SIZE(RFPMAT),SHAPE(RFPMAT)

! if LSTRHD=T, GMR has already been allocated in SUALDYN.
! if LSTRHD=F, GMR must be allocated there.
IF (.NOT.ALLOCATED(GMR)) THEN
  ALLOCATE(GMR(NSPEC,2))
  WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GMR      ',SIZE(GMR),SHAPE(GMR)
ENDIF

IF (.NOT.LSTRHD) THEN
  ! if LSTRHD=T, GMR has already been computed under SUDYN.
  ! if LSTRHD=F, GMR must be filled there.
  CALL SUSPGM(NULOUT,GMR(1,1),GMR(1,2))
ENDIF

ZEPS=1.E-8

!      ----------------------------------------------------------------

!*       2.    COMPUTES RFPMAT.
!              ----------------

DO J=1,NFPDOM

  IF (NEXPMFPSF(J) == 0) THEN

    ! -- The mapping factor is ignored and RFPMAT is taken equal to "f"

    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      IS0=NSE0L(JMLOC)

      ZOU(IM:NSMAX,IM:NSMAX)=0.0_JPRB
      DO JN=IM,NSMAX
        ZOU(JN,JN)=RFPFIL(JN,J)
      ENDDO

      ISE=IOFF(JMLOC)
      DO JN2=IM,NSMAX
        DO JN=IM,NSMAX
          ISE=ISE+1
          RFPMAT(ISE,J)=ZOU(JN,JN2)
        ENDDO
      ENDDO
    ENDDO

  ELSE

    ! -- The mapping factor is taken into account

    ZEXPO=1.0_JPRB/REAL(NEXPMFPSF(J),JPRB)
    ! * computes g=f^(1/NEXPMFPSF(J)) 
    DO JN=0,NSMAX
      ZFPFIL(JN)=MIN( 1.0_JPRB ,MAX( ZEPS , RFPFIL(JN,J)**ZEXPO ))
    ENDDO

    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      IS0=NSE0L(JMLOC)

      ! * computes M (1-g)/g
      ZIN(IM:NSMAX,IM:NSMAX)=0.0_JPRB
      DO JN=IM,NSMAX
        ZIN(JN,JN)=(1.0_JPRB-ZFPFIL(JN))/ZFPFIL(JN)
      ENDDO
      CALL MXTRMA(NSMAX+1-IM,NSMAX+1-IM,NSMAX+1-IM,1,&
       & GMR(IS0+1,1),GMR(IS0+1,2),GMR(IS0+1,2),&
       & ZIN(IM:NSMAX,IM:NSMAX),ZOU(IM:NSMAX,IM:NSMAX))  

      ! * computes [1 + M (1-g)/g] (for each IM this is a tridiagonal matrix)
      ZIN(IM:NSMAX,IM:NSMAX)=ZOU(IM:NSMAX,IM:NSMAX)
      DO JN=IM,NSMAX
        ZIN(JN,JN)=ZIN(JN,JN)+1.0_JPRB
      ENDDO

      ! * computes [1 + M (1-g)/g]^-NEXPMFPSF (inversion via a LU factorisation)
      DO JN=IM,NSMAX
        ZDI(JN)=ZIN(JN,JN)
      ENDDO
      DO JN=IM+1,NSMAX
        ZEI(JN-1)=ZIN(JN,JN-1)
        ZES(JN-1)=ZIN(JN-1,JN)
      ENDDO
      ! LU factorisation of [1 + M (1-g)/g].
      CALL SUHERT(NSMAX+1-IM,1,1,ZDI(IM:NSMAX),ZEI(IM:NSMAX),ZES(IM:NSMAX),&
       & ZOA(IM:IM,IM:NSMAX),ZOB(IM:IM,IM:NSMAX),ZOG(IM:IM,IM:NSMAX))  
      DO JN=IM+1,NSMAX
        ZOA(JN,IM:NSMAX)=ZOA(IM,IM:NSMAX)
        ZOB(JN,IM:NSMAX)=ZOB(IM,IM:NSMAX)
        ZOG(JN,IM:NSMAX)=ZOG(IM,IM:NSMAX)
      ENDDO
      ! computes [1 + M (1-g)/g]^-NEXPMFPSF
      DO JQ=1,NEXPMFPSF(J)
        IF (JQ == 1) THEN
          ! fill ZIN with identity matrix
          ZIN(IM:NSMAX,IM:NSMAX)=0.0_JPRB
          DO JN=IM,NSMAX
            ZIN(JN,JN)=1.0_JPRB
          ENDDO
        ELSE
          ! fill ZIN with ZOU computed at the previous iteration
          ZIN(IM:NSMAX,IM:NSMAX)=ZOU(IM:NSMAX,IM:NSMAX)
        ENDIF
        ! solve [1 + M (1-g)/g]*X=[1 + M (1-g)/g]^(1-JQ)
        !  => gives X=[1 + M (1-g)/g]^(-JQ) in array ZOU
        CALL MXTURHD(NSMAX+1-IM,NSMAX+1-IM,NSMAX+1-IM,-2,.TRUE.,&
         & ZOA(IM:NSMAX,IM:NSMAX),ZOB(IM:NSMAX,IM:NSMAX),ZIN(IM:NSMAX,IM:NSMAX),ZOU(IM:NSMAX,IM:NSMAX))  
        CALL MXTURHD(NSMAX+1-IM,NSMAX+1-IM,NSMAX+1-IM,3,.FALSE.,&
         & ZOA(IM:NSMAX,IM:NSMAX),ZOG(IM:NSMAX,IM:NSMAX),ZIN(IM:NSMAX,IM:NSMAX),ZOU(IM:NSMAX,IM:NSMAX))  
      ENDDO

      ! * fills RFPMAT
      ISE=IOFF(JMLOC)
      DO JN2=IM,NSMAX
        DO JN=IM,NSMAX
          ISE=ISE+1
          RFPMAT(ISE,J)=MIN(1.0_JPRB,MAX(-1.0_JPRB,ZOU(JN2,JN)))
        ENDDO
      ENDDO

    ENDDO

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPUF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPUF
