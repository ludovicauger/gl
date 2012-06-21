      SUBROUTINE SETE(ISERIES,ISATID,ISUBTYPE,PSSVB,KSFTYP,IRETYP,
     *                NDVCH,KDVCH,TBSDEV,ETB)

! ROUTINE.
! --------
!     SETE       

! PURPOSE.
! --------
!     ROUTINE CALLED BY VARAN SETUP TB ERROR COVARIANCE MATRIX

! INTERFACE.
! ----------
!     CALL SETE(ISERIES,ISATID,ISUBTYPE,PSSV,IRETYP,NDVCH,KDVCH,TBSDEV,ETB)

! INPUT.
! ------
!   ISERIES  - satellite series index from available list
!   ISATID   - satellite id index from available list
!   ISUBTYPE - satellite subtype index from available list
!   PSSVB  - Model surface skin variables
!   KSFTYP - Surface type 
!   IRETYP - TOVS cloud clearing path
!   NDVCH  - number of adjusting TOVS channels
!   KDVCH  - indices of adjusting TOVS channels

! OUTPUT.
! -------
!   TBSDEV - brightness temperature error standard deviations  
!   ETB    - brightness temperature error covariance matrix    

! EXTERNALS.
! ----------
!   NONE

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series, id's and subtypes
! Modified to include use over land by Roger Saunders (Apr 97)
! Rose Munro (Sept 97) Modified to include RTOVS
! Rose Munro (Aug 98) Modified for new interface

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: ISERIES,ISATID,ISUBTYPE
      REAL,    INTENT(IN)  :: PSSVB(JPRTSSV)
      INTEGER, INTENT(IN)  :: KSFTYP, IRETYP
      INTEGER, INTENT(IN)  :: NDVCH
      INTEGER, INTENT(IN)  :: KDVCH(NDVCH)
      REAL,    INTENT(OUT) :: TBSDEV(NDVCH)
      REAL,    INTENT(OUT) :: ETB(NDVCH,NDVCH)

!  Common Blocks

#include "comidsat.h"
#include "comtber.h"

!  Local Variables

      INTEGER :: IREC, J

! Start of Routine
! ----------------

!  Build up matrix from diagonals

      SELECT CASE(IRETYP)
      CASE(32)
        IREC=1
      CASE(16)
        IREC=2
      CASE(8)
        IREC=3
      CASE DEFAULT
        CALL ABOR1('SETE: BAD RETREVAL TYPE')
      END SELECT

!  Sea-ice check only for TOVS channels at present

      SELECT CASE(KSERIES(ISERIES))
      CASE(1)  ! TOVS 
        DO J=1,NDVCH

          TBSDEV(J) = RMTBERR(ISERIES,ISATID,ISUBTYPE,IREC,KDVCH(J)) ! Sea
! Inflate sigmaO for HIRS 1,2,3 by 1.5
          IF( (KDVCH(J) == 1).OR.(KDVCH(J) == 2).OR.(KDVCH(J) == 3) 
     &	      .OR.(KDVCH(J) ==11).OR.(KDVCH(J) ==12)
     &	      .OR.(KDVCH(J) ==25).OR.(KDVCH(J) ==26) ) THEN
              TBSDEV(J) = 1.5 * TBSDEV(J)
          ENDIF
! Sea-ice 
          IF((KSFTYP == 1) .AND. (PSSVB(1) <= 271.45)) THEN
            IF ( (KDVCH(J) == 4)  .OR. (KDVCH(J) == 5) .OR.
     *           (KDVCH(J) == 6)  .OR. (KDVCH(J) == 7) .OR.
     *           (KDVCH(J) == 8)  .OR. (KDVCH(J) == 9) .OR.
     *           (KDVCH(J) == 10) .OR. (KDVCH(J) == 13).OR.
     *           (KDVCH(J) == 14) .OR. (KDVCH(J) == 15) ) THEN
              TBSDEV(J) = 2.0 * 
     *        RMTBERR(ISERIES,ISATID,ISUBTYPE,IREC,KDVCH(J))
              TBSDEV(J) = 3.0 * TBSDEV(J)  ! inflate more over Meteo-France sea-ice
            ELSEIF  ( (KDVCH(J) == 11) .OR. (KDVCH(J) == 12)) THEN
!              TBSDEV(J) = 3.0 * TBSDEV(J)  ! inflate channel 12 over Meteo-France sea-ice
              TBSDEV(J) = 2.0 * TBSDEV(J)  ! inflate channel 12 over Meteo-France sea-ice
            ELSEIF  (KDVCH(J) == 22) THEN
              TBSDEV(J) = 1.0              ! Set MSU-2 to 1.0K
              TBSDEV(J) = 3.0 * TBSDEV(J)  ! inflate more over Meteo-France sea-ice
            ENDIF
          ENDIF
! Land
          IF (KSFTYP == 0) THEN
            IF ( (KDVCH(J) == 4)  .OR. (KDVCH(J) == 5)  .OR.
     *         (KDVCH(J) == 6)    .OR. (KDVCH(J) == 7)  .OR.
     *         (KDVCH(J) == 8)    .OR. (KDVCH(J) == 9)  .OR.
     *         (KDVCH(J) == 10)   .OR. (KDVCH(J) == 13) .OR.
     *         (KDVCH(J) == 14)   .OR. (KDVCH(J) == 15) ) THEN
              TBSDEV(J) = 2.0*TBSDEV(J)    ! Set to 2x sea value
              TBSDEV(J) = 1.5 * TBSDEV(J)  ! inflate more over Meteo-France land (active for ch.6)
!            ELSEIF  (KDVCH(J) == 12) THEN
!              TBSDEV(J) = 1.5 * TBSDEV(J)  ! inflate channel 12 over Meteo-France land
            ELSEIF (KDVCH(J) == 22) THEN
              TBSDEV(J) = 1.0              ! Set MSU-2 to 1.0K
              TBSDEV(J) = 1.5 * TBSDEV(J)  ! inflate more over Meteo-France land 
            ENDIF
          ENDIF

        END DO
      CASE DEFAULT
        DO J=1,NDVCH
          TBSDEV(J) = RMTBERR(ISERIES,ISATID,ISUBTYPE,IREC,KDVCH(J))
        ENDDO
      END SELECT

      ETB = 0.0
      DO J=1, NDVCH
        ETB(J,J) = TBSDEV(J)*TBSDEV(J)
      END DO

! End of Routine
! --------------

      RETURN
      END SUBROUTINE SETE
