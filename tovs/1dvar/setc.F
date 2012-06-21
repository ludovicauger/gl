       SUBROUTINE SETC(XLAT,XLON,PSSVB,KSFTYP,C,CREL)

! ROUTINE.
! --------
!     SETC    

! PURPOSE.
! --------
!     ROUTINE CALLED BY VARAN TO SELECT APPROPRIATE BACKGROUND 
!     ERROR COVARIANCE FOR THE 1DVAR ANALYSIS

! INTERFACE.
! ----------
!     CALL SETC(XLAT,XLON,PSSVB,KSFTYP,C,CREL)

! INPUT.
! ------
!   XLAT   - TOVS lat         
!   XLON   - TOVS lon         
!   PSSVB  - model background surface skin variables
!   KSFTYP - TOVS surface type (0=land/1=sea)

! OUTPUT.
! -------
!   C      - background error covariance                       
!   CREL   - damped  background error covariance                       

! EXTERNALS.
! ----------
!   NONE   

! AUTHOR.
! -------
! Tony McNally (July 95)
! Modified profile vector length
! Converted to F90 by Brett Harris (Jun 97)

      USE YOMLUN, ONLY : NULOUT

#include "param_1dvar.h"

      INTEGER, PARAMETER :: NL=JPRTLEV

!  Dummy Variables

      REAL,    INTENT(IN)  :: XLAT, XLON
      REAL,    INTENT(IN)  :: PSSVB(JPRTSSV)
      INTEGER, INTENT(IN)  :: KSFTYP
      REAL,    INTENT(OUT) :: C(JPTLNPF,JPTLNPF), CREL(JPTLNPF,JPTLNPF)

!  Common blocks

#include "combker.h"
#include "comauxdv.h"

!  Local Variables

      REAL :: XMULT(JPTLNPF)
      REAL :: T(JPRTLEV), Q(JPRTLEV)
      REAL :: RHERR(JPRTLEV), RHERR2(JPRTLEV), RH(JPRTLEV), QER(JPRTLEV)

      INTEGER :: i, IL, J

      REAL :: POLFAC(JPTLNPF) = (/ (1.0,i=1,JPTLNPF) /)   ! Set to one for all levels rather
                                                          ! than treat 10mb differently

!      REAL :: POLFAC(JPTLNPF) = (/ (1.0,i=1,7), 0.5, (1.0,i=1,35),
!     *                             (1.0,i=1,98) /)

! Start of Routine
! ----------------

!  Build up large matrix from small CF72

      C = 0.0
      CREL = 0.0

      C(1:JPTLNPF-8,1:JPTLNPF-8) = FCBKERR(1:JPTLNPF-8,1:JPTLNPF-8)
      CREL(1:JPTLNPF-8,1:JPTLNPF-8) = FCBKERR(1:JPTLNPF-8,1:JPTLNPF-8)

!  Apply damping factors to unstable parameters

      CREL(IOFS+5,IOFS+5) = C(IOFS+5,IOFS+5)*YO3DMP*YO3DMP
      CREL(IOFS+6,IOFS+6) = C(IOFS+6,IOFS+6)*YPCDMP*YPCDMP
      CREL(IOFS+7,IOFS+7) = C(IOFS+7,IOFS+7)*YNCDMP*YNCDMP
      CREL(IOFS+8,IOFS+8) = C(IOFS+8,IOFS+8)*YEMDMP*YEMDMP

!  Inflate errors south of 50 deg

      XMULT(1:JPTLNPF) = 1.0

      IF (XLAT <= -50.0) THEN
        XMULT(8:43) = MIN((1.0-(XLAT+50.0)/10.0),3.0)*POLFAC(8:43)
      ENDIF

      DO I=1, JPTLNPF
        DO J=1, JPTLNPF
          IF (I /= J) THEN
            IF ((I >= IOFS+5) .OR. (J >= IOFS+5)) THEN
              C(I,J) = 0.0
              CREL(I,J) = 0.0
            ENDIF
          ENDIF
          C(I,J) = C(I,J)*XMULT(I)*XMULT(J)
          CREL(I,J) = CREL(I,J)*XMULT(I)*XMULT(J)
        ENDDO
      ENDDO

!  Inflate surface error for land or sea ice

      IF (KSFTYP == 0) THEN
        C(IOFS+1,IOFS+1)    = 16.0
        C(IOFS+3,IOFS+3)    = 20.25
        CREL(IOFS+1,IOFS+1) = 16.0
        CREL(IOFS+3,IOFS+3) = 20.25
!       WRITE(NULOUT,*) 
!    *  'LAND SURFACE FORECAST ERROR INFLATED ', XLAT, XLON
      ENDIF

      IF ((KSFTYP == 1) .AND. (PSSVB(1) <= 271.45)) THEN
        C(IOFS+1,IOFS+1)    = 16.0
        C(IOFS+3,IOFS+3)    = 20.25
        CREL(IOFS+1,IOFS+1) = 16.0
        CREL(IOFS+3,IOFS+3) = 20.25
!       WRITE(NULOUT,*) 
!    *  'SEA-ICE SURFACE FORECAST ERROR INFLATED ', XLAT, XLON
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE SETC
