      PROGRAM BUFR_SCREEN_MERIS       
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input MERIS TCWV satellite data & change BUFR subtype from 212 to 215    
!
!     METHOD
!     ------
!     Decode input bufr file - thin data and encode output bufr file
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     AUTHOR.
!     -------
!      

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDLAT, ZDLON, ZTCWV, ZCODP, ZCTPR
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, IEL, IK, IE
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, NLAT, NLON, ILAT, ILON
      
      LOGICAL, ALLOCATABLE :: LLMASK (:,:)
    
!* Allocate Bufr arrays 
      CALL BUFR_ALLOC

!* Set parameters for pre-screening
      ZDLAT = 0.5_JPRB
      ZDLON = 0.5_JPRB
      
      READ (5,*) ZDLAT, ZDLON
      IUNIT  = 1
      IOUNIT = 2
      KDLEN  = 3

!* Set up gridding mask
      NLAT = ANINT (180.0_JPRB / ZDLAT) + 1
      NLON = ANINT (360.0_JPRB / ZDLON) + 1
      ALLOCATE (LLMASK (NLAT,NLON))
      LLMASK (:,:) = .TRUE.

!* Open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'envisat_meris.psc' ,'W',IRET)
      CALL PBOPEN (IUNIT ,'envisat_meris.full','R',IRET)

      IF(IRET == -1) STOP 'OPEN FAILED'
      IF(IRET == -2) STOP 'Invalid file name'
      IF(IRET == -3) STOP 'Invalid open mode specified'
      
      I_MESSAGE = 0
      IRET      = 0
      
      DO WHILE (IRET /= -1) 
          KBUFL = 0
          CALL PBBUFR (IUNIT, KBUFF, JBYTE, KBUFL, IRET) 
 
          IF (IRET == 0) THEN

!* expand bufr message
              JERR = 0
              CALL BUS012 (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, JERR)

              I_MESSAGE = I_MESSAGE + 1
              
              IF (JERR == 0) THEN
                 IF (KSUP(6) > 1) THEN
                     IEL = JWORK / KSUP (6)
                 ELSE 
                     IEL = KELEM
                 ENDIF
                     
                 CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                            & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)

                 CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
                 IF (JERR /= 0) CALL EXIT (2)

                 I_SUBSET = 0

                 DO IK = 1, KSUP (6)
                    ZLAT = VALUES ((IK-1)*IEL+12)
                    ZLON = VALUES ((IK-1)*IEL+13)
		    
!* TCWV and cloud optical depth/top pressure (the latter could be used later to validate model clouds)
		    ZTCWV = VALUES ((IK-1)*IEL+24)
		    ZCTPR = VALUES ((IK-1)*IEL+19)
		    ZCODP = VALUES ((IK-1)*IEL+20)
		    
		    ILAT = ANINT ((ZLAT +  90.0_JPRB) / ZDLAT) + 1
		    ILON = ANINT ((ZLON + 180.0_JPRB) / ZDLON) + 1
		    
		    IF (LLMASK (ILAT,ILON) .AND. ILAT >=1 .AND. ILAT <= NLAT &
		                         & .AND. ILON >=1 .AND. ILON <= NLON &
					 & .AND. ZTCWV >= 1.0_JPRB .AND. ZTCWV <= 70.0_JPRB &
					 & .AND. ZCODP == ZCTPR) THEN
                        DO IE = 1, IEL
                           ZVALUES (I_SUBSET*IEL+IE)=VALUES((IK-1)*IEL+IE)
                        ENDDO
                        I_SUBSET = I_SUBSET + 1                    		    		    
		    
		        LLMASK (ILAT,ILON) = .FALSE.                    
                     ENDIF
                 ENDDO   

                 IF (I_SUBSET > 0) THEN
                     KSEC1 (6) = 3         ! ensures that MERIS becomes SATEM and not SATOB as with BUFR message type 5
                     KSEC3 (3) = I_SUBSET
                     CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                                &  KTDLEN, KTDLST, KDLEN, KDATA, IEL,&
                                &  KVALS, ZVALUES, CVALS, KBUFL, KBUFR, JERR) 
                     CALL PBWRITE (IOUNIT, KBUFR, KBUFL*4, IRET)
                 ENDIF
              ELSE
                 WRITE (*,*) 'Error in BUS012: ', JERR
                 WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
             ENDIF
         ENDIF
      ENDDO
      WRITE (*,*) 'End of MERIS TCWV pre-screening:', I_MESSAGE
      
      DEALLOCATE (LLMASK)

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_MERIS
