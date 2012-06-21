      SUBROUTINE TRANSLATE_ID(MAX_SERIES,NSERIES,NSATID,NSUBTYPE,
     &                        KSERIES,ISERIES,ISATID,ISUBTYPE,
     &                        ICOEF)

! ROUTINE.
! --------
!    TRANSLATE_ID

! PURPOSE.
! --------
! ROUTINE CALLED BY TOVSCODE TO TRANSLATE FROM SATELLITE
! SERIES, ID AND SUBTYPE POINTERS IN THE LIST OF REQUESTED POSSIBILITIES
! TO THE INDEX IN RTTOV (TOVSCODE)

! INTERFACE.
! ----------
!    CALL TRANSLATE_ID(MAX_SERIES,NSERIES,NSATID,NSUBTYPE,
!                      ISERIES,ISATID,ISUBTYPE,ICOEF)

! INPUT.
! ------

!    MAX_SERIES      - Maximum number of requested satellite series
!    NSERIES         - Number of requested satellite series
!    NSATID          - Number of requested satellite id's per series
!    NSUBTYPE        - Number of requested satellite subtypes per series
!    KSERIES         - List of requested satellite series
!    ISERIES         - Satellite series index in list
!    ISATID          - Sat id index in list
!    ISUBTYPE        - Subtype pointer in list

! OUTPUT.
! -------

!    ICOEF - Radiative transfer index

! AUTHOR.
! -------
! Rose Munro (December 97)

! Dummy Variables
! ---------------

      INTEGER :: NSERIES,NSATID(MAX_SERIES),NSUBTYPE(MAX_SERIES)
      INTEGER :: KSERIES(MAX_SERIES),ISERIES,ISATID,ISUBTYPE
      INTEGER :: ICOEF

! Local Variables
! ---------------

      INTEGER :: I

! Start of Routine
! ----------------

      ICOEF = 0

      DO I = 1, ISERIES - 1

        IF (KSERIES(I) == 1) THEN 
          ICOEF = ICOEF + NSATID(I)
        ELSE
          ICOEF = ICOEF + NSATID(I) * NSUBTYPE(I)
        END IF

      END DO

      IF (KSERIES(ISERIES) == 1) THEN 
        ICOEF = ICOEF + ISATID
      ELSE
        ICOEF = ICOEF + NSATID(ISERIES) * (ISUBTYPE - 1) + ISATID 
      END IF

      RETURN
      END
