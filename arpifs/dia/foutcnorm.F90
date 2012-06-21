SUBROUTINE FOUTCNORM(LDFOUTCNORM,KU,KF,KDGL,KNMAX,CDF,PF)

#include "tsmbkind.h"

#ifdef DOC

!**** *FOUTCNORM*   - PRINTS NORMS ON FOURIER COEFFICIENTS OF TRANSMISSION
!                     COEFFICIENTS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *FOUTCNORM(.....)*

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          LDFOUTCNORM     - controls which norms have to be printed.
!          KU              - logical output unit.
!          KF              - pseudo-vertical dimension of array PF.
!          KDGL            - number of latitudes.
!          KNMAX           - truncation.
!          CDF             - field identifier.
!          PF              - field, statistics on which have to be done.
! 

!        * OUTPUT:

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       none

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP). 

!     Modifications.
!     --------------
!        Original : FEB 1999

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
LOGICAL,INTENT(IN)       :: LDFOUTCNORM(4)
INTEGER_M,INTENT(IN)     :: KU
INTEGER_M,INTENT(IN)     :: KF
INTEGER_M,INTENT(IN)     :: KDGL
INTEGER_M,INTENT(IN)     :: KNMAX
CHARACTER*5,INTENT(IN)   :: CDF
REAL_B,INTENT(IN)        :: PF(1:KF,0:2*KNMAX,1:KDGL)

! * LOCAL INTEGER:
INTEGER_M :: JF
INTEGER_M :: JGL
INTEGER_M :: JM

! * LOCAL LOGICAL:
LOGICAL LLFOUTCNORM

! * LOCAL REAL:
REAL_B :: ZIM
REAL_B :: ZMOY
REAL_B :: ZMOY2(1:KDGL)
REAL_B :: ZMOY3(1:KF)
REAL_B :: ZSTD
REAL_B :: ZSTD2(1:KDGL)
REAL_B :: ZSTD3(1:KF)
REAL_B :: ZSTD4(1:2*KNMAX)
REAL_B :: ZRE

! ------------------------------------------------------------------

! 0/ Preliminary prints:

LLFOUTCNORM=LDFOUTCNORM(2).OR.LDFOUTCNORM(3).OR.LDFOUTCNORM(4)

IF (LLFOUTCNORM) THEN
  CALL FLUSH(KU)
  WRITE (KU,*)
  WRITE (KU,'(1X,A)') ' ===  STATISTICS IN FOUTCNORM === '
  WRITE (KU,*)
ENDIF

! ------------------------------------------------------------------

! 1/ Global statistics:

IF (LDFOUTCNORM(1)) THEN
! * average:
  ZMOY=_ZERO_
  DO JF=1,KF
    DO JGL=1,KDGL
      ZMOY=ZMOY+PF(JF,0,JGL)
    ENDDO
  ENDDO
  ZMOY=ZMOY/(REAL(KF,JPRB)*REAL(KDGL,JPRB))
! * standard deviation:
  ZSTD=_ZERO_
  DO JM=1,KNMAX
    DO JF=1,KF
      DO JGL=1,KDGL
        ZSTD=ZSTD+_TWO_*PF(JF,2*JM-1,JGL)*PF(JF,2*JM-1,JGL) &
         &+_TWO_*PF(JF,2*JM,JGL)*PF(JF,2*JM,JGL)
      ENDDO
    ENDDO
  ENDDO 
  ZSTD=ZSTD/(REAL(KF,JPRB)*REAL(KDGL,JPRB))
  ZSTD=SQRT(ZSTD)
  WRITE(KU,'(1X,A,A,A,E20.14,A,E20.14)') &
   &' - GLOBAL AVERAGE AND ST. DEV. OF FIELD ',CDF,': ', &
   &ZMOY,', ',ZSTD
ENDIF

! ------------------------------------------------------------------

! 2/ Statistics per latitude:

IF (LDFOUTCNORM(2)) THEN
! * average:
  ZMOY2(1:KDGL)=_ZERO_
  DO JF=1,KF
    ZMOY2(1:KDGL)=ZMOY2(1:KDGL)+PF(JF,0,1:KDGL)
  ENDDO
  ZMOY2(1:KDGL)=ZMOY2(1:KDGL)/REAL(KF,JPRB)
! * standard deviation:
  ZSTD2(1:KDGL)=_ZERO_
  DO JM=1,KNMAX
    DO JF=1,KF
      ZSTD2(1:KDGL)=ZSTD2(1:KDGL) &
       &+_TWO_*PF(JF,2*JM-1,1:KDGL)*PF(JF,2*JM-1,1:KDGL) &
       &+_TWO_*PF(JF,2*JM,1:KDGL)*PF(JF,2*JM,1:KDGL)
    ENDDO
  ENDDO
  ZSTD2(1:KDGL)=ZSTD2(1:KDGL)/REAL(KF,JPRB)
  ZSTD2(1:KDGL)=SQRT(ZSTD2(1:KDGL))
  WRITE(KU,*)
  DO JGL=1,KDGL
    WRITE(KU,'(1X,A,A,A,I4,A,E20.14,A,E20.14)') &
     &' - AVERAGE AND ST. DEV. OF FIELD ',CDF, &
     &' FOR LATITUDE ',JGL,': ', &
     &ZMOY2(JGL),', ',ZSTD2(JGL)
  ENDDO
ENDIF

! ------------------------------------------------------------------

! 3/ Statistics per layer:

IF (LDFOUTCNORM(3)) THEN
! * average:
  ZMOY3(1:KF)=_ZERO_
  DO JGL=1,KDGL
    ZMOY3(1:KF)=ZMOY3(1:KF)+PF(1:KF,0,JGL)
  ENDDO
  ZMOY3(1:KF)=ZMOY3(1:KF)/REAL(KDGL,JPRB)
! * standard deviation:
  ZSTD3(1:KF)=_ZERO_
  DO JM=1,KNMAX
    DO JGL=1,KDGL
      ZSTD3(1:KF)=ZSTD3(1:KF) &
       &+_TWO_*PF(1:KF,2*JM-1,JGL)*PF(1:KF,2*JM-1,JGL) &
       &+_TWO_*PF(1:KF,2*JM,JGL)*PF(1:KF,2*JM,JGL)
    ENDDO
  ENDDO
  ZSTD3(1:KF)=ZSTD3(1:KF)/REAL(KDGL,JPRB)
  ZSTD3(1:KF)=SQRT(ZSTD3(1:KF))
  WRITE(KU,*)
  DO JF=1,KF
    WRITE(KU,'(1X,A,A,A,I4,A,E20.14,A,E20.14)') &
     &' - AVERAGE AND ST. DEV. OF FIELD ',CDF, &
     &' FOR LAYER ',JF,': ',ZMOY3(JF),', ',ZSTD3(JF)
  ENDDO
ENDIF

! ------------------------------------------------------------------

! 4/ Statistics per wavenumber:

IF (LDFOUTCNORM(4)) THEN
  ZSTD4(1:2*KNMAX)=_ZERO_
  DO JF=1,KF
    DO JGL=1,KDGL
      ZSTD4(1:2*KNMAX)=ZSTD4(1:2*KNMAX) &
       &+_TWO_*PF(JF,1:2*KNMAX,JGL)*PF(JF,1:2*KNMAX,JGL)
    ENDDO
  ENDDO
  ZSTD4(1:2*KNMAX)=ZSTD4(1:2*KNMAX)/(REAL(KDGL,JPRB)*REAL(KF,JPRB))
  ZSTD4(1:2*KNMAX)=SQRT(ZSTD4(1:2*KNMAX))
  WRITE(KU,*)
  DO JM=1,KNMAX
    ZRE=ZSTD4(2*JM-1)
    ZIM=ZSTD4(2*JM)
    WRITE(KU,'(1X,A,A,A,I4,A,E20.14,A,E20.14)') &
     &' - RE AND IM CONTRIBUTION TO ST. DEV. OF FIELD ',CDF, &
     &' FOR WAVENUMBER ',JM,': ', &
     &ZRE,', ',ZIM
  ENDDO
ENDIF

! ------------------------------------------------------------------

! 5/ End prints:

IF (LLFOUTCNORM) THEN
  WRITE (KU,*)
  WRITE (KU,'(1X,A)') ' ===  END STATISTICS IN FOUTCNORM === '
  WRITE (KU,*)
  CALL FLUSH(KU)
ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE FOUTCNORM
