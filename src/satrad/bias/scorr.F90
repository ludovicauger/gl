FUNCTION SCORR(LAT,ICHAN,JSCAN,ISERIES,ISATID,ISUBTYPE)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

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
      USE YOMLUN2 , ONLY : NULERR
      USE COMIDSAT
      USE COMSCOR

!  Dummy Variables
      IMPLICIT NONE

      REAL(KIND=JPRB) :: SCORR
      REAL(KIND=JPRB) :: ZTMP1,ZTMP

      REAL(KIND=JPRB),    INTENT(IN)  :: LAT           ! TOVS latitude
      INTEGER(KIND=JPIM), INTENT(IN)  :: ICHAN         ! TOVS channel
      INTEGER(KIND=JPIM), INTENT(IN)  :: JSCAN         ! scan position
      INTEGER(KIND=JPIM), INTENT(IN)  :: ISERIES,ISATID,ISUBTYPE 
                                            ! Indices in pointer array  


!  Local Variables

      INTEGER(KIND=JPIM) :: SBAND, BOFF
      REAL(KIND=JPRB)    :: BLAT, BDIV

! Start of Routine
! ----------------

      IF (NS(ISERIES,ISATID,ISUBTYPE) == -1) THEN
        IF(.NOT.SCCOEF(ICHAN,JSCAN,1)%MSETUPSCC == JPSETUPS) THEN
           SCORR=0.
           WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
               'FOR the channel', ICHAN,&
               'FOR the number of scan position ',JSCAN,&
               'FOR the first scan band ' ,&
               'FOR the number of satellite series ', ISERIES,&
               'FOR the number of satellite used by this serie ',ISATID,&
               'and FOR number of subtypes used by this serie ',ISUBTYPE
        ELSE
           SCORR=SCCOEF(ICHAN,JSCAN,1)%DATASO(ISERIES,ISATID,ISUBTYPE)
        ENDIF
        RETURN
      ELSE IF ((NS(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.&
              (NS(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
      
        BOFF=NS(ISERIES,ISATID,ISUBTYPE)/2 + 1                 ! Array offset, assume NS is even.
        BDIV=180.0/NS(ISERIES,ISATID,ISUBTYPE) + 0.0001        ! Band width.

        SBAND=FLOOR(LAT/BDIV) + BOFF
        BLAT=FLOOR(LAT/BDIV)*BDIV

        IF (LAT >= BLAT+BDIV/2) THEN

          IF (SBAND < JBAND) THEN
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND+1)%MSETUPSCC == JPSETUPS) THEN
              ZTMP=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND+1,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             ZTMP=SCCOEF(ICHAN,JSCAN,SBAND+1)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND)%MSETUPSCC == JPSETUPS) THEN
              ZTMP1=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             ZTMP1=SCCOEF(ICHAN,JSCAN,SBAND)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
            SCORR=((LAT-(BLAT+BDIV/2))*ZTMP&
                   + ((BLAT+3*BDIV/2)-LAT)*ZTMP1)/BDIV
          ELSE
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND)%MSETUPSCC == JPSETUPS) THEN
              SCORR=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             SCORR=SCCOEF(ICHAN,JSCAN,SBAND)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
          ENDIF

        ELSEIF (LAT < BLAT+BDIV/2) THEN

          IF (SBAND > 1) THEN
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND)%MSETUPSCC == JPSETUPS) THEN
              ZTMP=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             ZTMP=SCCOEF(ICHAN,JSCAN,SBAND)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND-1)%MSETUPSCC == JPSETUPS) THEN
              ZTMP1=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND-1,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             ZTMP1=SCCOEF(ICHAN,JSCAN,SBAND-1)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
            SCORR=((LAT-(BLAT-BDIV/2))*ZTMP&
         + ((BLAT+BDIV/2)-LAT)*ZTMP1)/BDIV
          ELSE
           IF(.NOT.SCCOEF(ICHAN,JSCAN,SBAND)%MSETUPSCC == JPSETUPS) THEN
              SCORR=0.
              WRITE(NULERR,*) 'SCCOEF NOT ALLOCATED and NOT INITIALISED',&
                  'FOR the channel', ICHAN,&
                  'FOR the number of scan position ',JSCAN,&
                  'FOR the number of scan band ' ,SBAND,&
                  'FOR the number of satellite series ', ISERIES,&
                  'FOR the number of satellite used by this serie ',ISATID,&
                  'and FOR number of subtypes used by this serie ',ISUBTYPE
           ELSE
             SCORR=SCCOEF(ICHAN,JSCAN,SBAND)%DATASO(ISERIES,ISATID,ISUBTYPE)
           ENDIF
          ENDIF

        END IF

      ELSE IF (NS(ISERIES,ISATID,ISUBTYPE) == 999) THEN
        SCORR = 0      
      ENDIF

! End of Routine
! --------------

      RETURN
END FUNCTION SCORR
