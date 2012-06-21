FUNCTION SCORR(LAT,ICHAN,JSCAN,ISERIES,ISATID,ISUBTYPE)
#include "tsmbkind.h" 

! ROUTINE
! -------
!     SCORR

! PURPOSE.
! --------
!     ROUTINE CALLED BY GETBIAS TO GET TOVS SCAN CORRECTION
!     USING EITHER GLOBAL CORRECTIONS OR INTERPOLATED
!     LATITUDE DEPENDENT CORRECTIONS.

! INTERFACE.
! ----------
!     SCORR(LAT,ICHAN,JSCAN,ISERIES,ISATID,ISUBTYPE)

! INPUT.
! ------
!     LAT      - observation latitude
!     ICHAN    - channel number
!     JSCAN    - scan position
!     ISERIES  - satellite series index in available list
!     ISATID   - satellite id index in available list
!     ISUBTYPE - satellite subtype index in available list

! OUTPUT.
! -------
!     NONE (result returned as a function)

! EXTERNALS.
! ----------
!     NONE

! AUTHOR.
! -------
! Brett Harris (June 97)
! Rose Munro (97) Modified to include multiple satllite 
! series, id's and subtypes

      USE PARAM_1DVAR
      USE COMIDSAT
      USE COMSCOR

!  Dummy Variables
      IMPLICIT NONE

      REAL_B :: SCORR

      REAL_B,    INTENT(IN)  :: LAT           ! TOVS latitude
      INTEGER_M, INTENT(IN)  :: ICHAN         ! TOVS channel
      INTEGER_M, INTENT(IN)  :: JSCAN         ! scan position
      INTEGER_M, INTENT(IN)  :: ISERIES,ISATID,ISUBTYPE 
                                            ! Indices in pointer array  


!  Local Variables

      INTEGER_M :: SBAND, BOFF
      REAL_B    :: BLAT, BDIV

! Start of Routine
! ----------------

      IF (NS(ISERIES,ISATID,ISUBTYPE) == -1) THEN
        SCORR=SCCOEF(ICHAN,JSCAN,1,ISERIES,ISATID,ISUBTYPE)
        RETURN
      ELSE IF ((NS(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.&
              (NS(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
      
        BOFF=NS(ISERIES,ISATID,ISUBTYPE)/2 + 1                 ! Array offset, assume NS is even.
        BDIV=180.0/NS(ISERIES,ISATID,ISUBTYPE) + 0.0001        ! Band width.

        SBAND=FLOOR(LAT/BDIV) + BOFF
        BLAT=FLOOR(LAT/BDIV)*BDIV

        IF (LAT >= BLAT+BDIV/2) THEN

          IF (SBAND < JBAND) THEN
            SCORR=((LAT-(BLAT+BDIV/2))*&
           SCCOEF(ICHAN,JSCAN,SBAND+1,ISERIES,ISATID,ISUBTYPE)&
         + ((BLAT+3*BDIV/2)-LAT)*SCCOEF(ICHAN,JSCAN,SBAND,&
           ISERIES,ISATID,ISUBTYPE)) / BDIV
          ELSE
            SCORR=SCCOEF(ICHAN,JSCAN,SBAND,ISERIES,ISATID,ISUBTYPE)
          ENDIF

        ELSEIF (LAT < BLAT+BDIV/2) THEN

          IF (SBAND > 1) THEN
            SCORR=((LAT-(BLAT-BDIV/2))*&
           SCCOEF(ICHAN,JSCAN,SBAND,ISERIES,ISATID,ISUBTYPE)&
         + ((BLAT+BDIV/2)-LAT)*SCCOEF(ICHAN,JSCAN,SBAND-1,&
           ISERIES,ISATID,ISUBTYPE)) / BDIV
          ELSE
            SCORR=SCCOEF(ICHAN,JSCAN,SBAND,ISERIES,ISATID,ISUBTYPE)
          ENDIF

        END IF

      ELSE IF (NS(ISERIES,ISATID,ISUBTYPE) == 999) THEN
        SCORR = 0      
      ENDIF

! End of Routine
! --------------

      RETURN
END FUNCTION SCORR
