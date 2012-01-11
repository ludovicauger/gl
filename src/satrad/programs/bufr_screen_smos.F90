      PROGRAM BUFR_SCREEN_SMOS   
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input SMOS satellite data 
!
!     METHOD
!     ------
!     Decode input bufr file - screen/thin data and output bufr file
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
!     AUTHOR. J. Muñoz Sabater (thinning)
!     -------
!     

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM, ITB, IANG
      INTEGER (KIND=JPIM) :: I_PIXEL_THIN 
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC, IE, I_NREJECT
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, ISFC, II, JJ
      INTEGER (KIND=JPIM) :: IOFF, IYEAR 
      INTEGER (KIND=JPIM) :: I_005001, I_006001
      INTEGER (KIND=JPIM) :: I_004001, I_012080, I_025081  

      LOGICAL             :: LREJECT    
    
!*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2
      KDLEN = 3
      
      READ (5,*) I_PIXEL_THIN


!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'smos_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'smos_bufr.full','R',IRET)

      IF(IRET == -1) STOP 'OPEN FAILED'
      IF(IRET == -2) STOP 'Invalid file name'
      IF(IRET == -3) STOP 'Invalid open mode specified'
      
      I_MESSAGE = 0
      J_SUBSET  = 0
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
                 IF(IERR.NE.0) CALL EXIT(2)

                 CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
                 IF (JERR /= 0) CALL EXIT (2)

                 I_004001=0   ! year
                 I_005001=0   ! latitude
                 I_006001=0   ! longitude
                 I_012080=0   ! brightness temperature (real part)
                 I_025081=0   ! incidence angle for a sensing pixel

                 DO IK=1,KTDEXL
                   IF(KTDEXP(IK) == 004001) I_004001=IK
                   IF(KTDEXP(IK) == 005001 .AND. I_005001 == 0) I_005001=IK
                   IF(KTDEXP(IK) == 006001 .AND. I_006001 == 0) I_006001=IK
                   IF(KTDEXP(IK) == 012080) I_012080=IK
                   IF(KTDEXP(IK) == 025081) I_025081=IK
                 END DO

                 I_NREJECT= 0
                 I_SUBSET = 0
                 PRINT*, 'I_MESSAGE =',I_MESSAGE 
                 PRINT*, 'number of subsets =',KSUP (6)
                 DO IK = 1, KSUP (6), I_PIXEL_THIN
                    IOFF = (IK-1)*IEL
                    IYEAR = VALUES (IOFF+ I_004001)
                    !  IF(I_MESSAGE==10 .AND. IK<10) & 
                    !     & WRITE(NULOUT,*) 'IYEAR=',VALUES (IOFF+ I_004001)
                    ! Test similated data in the future, be acceptable in IFS
                    ! VALUES (IOFF+ I_004001) = 2008
                    !  IF(I_MESSAGE==10 .AND. IK<10) & 
                    !     & WRITE(NULOUT,*) 'VALUES (IOFF+ I_004001)=',VALUES (IOFF+ I_004001)
                    ZLAT  = VALUES (IOFF+ I_005001)
                    ZLON  = VALUES (IOFF+ I_006001)
                    ITB   = VALUES (IOFF+ I_012080)
                    IANG  = VALUES (IOFF+ I_025081)

                    !* Check for sensible brightness temperatures
                    IF( ITB > 350. .OR. ITB < 50. )  THEN
                       LREJECT=.TRUE.
                       I_NREJECT=I_NREJECT+1
                    ELSE
                       LREJECT=.FALSE.
                    END IF     

                    !
                    !* Check data validity 

                    IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                    &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                    !* If thinning wanted to be done as a function of angles, 
                    !  uncomment line below ( thinning done just for integer angles) 
                    !  or modify it.
!                   &   VALUES(IOFF+ I_025081) - FLOOR(VALUES(IOFF+ I_025081)) < 0.0001 .AND. &
                    &   .NOT. LREJECT  ) THEN   
!		    
                        DO IE = 1, IEL
                           ZVALUES (I_SUBSET*IEL+IE)=VALUES((IK-1)*IEL+IE)
                        ENDDO
                           I_SUBSET = I_SUBSET + 1                    
                    ENDIF

                  END DO
                  PRINT*, 'Number of rejected SMOS radiance(s):',I_NREJECT

                IF (I_SUBSET > 0) THEN
                   KSEC3 (3) = I_SUBSET
                   CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                              &  KTDLEN, KTDLST, KDLEN, KDATA, IEL,&
                              &  KVALS, ZVALUES, CVALS, KBUFL, KBUFR, JERR) 
                   IF(JERR.GT.0) CALL EXIT(2)
                   CALL PBWRITE (IOUNIT, KBUFR, KBUFL*4, IRET)
		ELSE
		   J_SUBSET = J_SUBSET + 1
                ENDIF
             ELSE
                WRITE (*,*) 'Error in BUS012: ', JERR
                WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
             ENDIF
          ENDIF
      ENDDO
      WRITE (*,*) 'End of SMOS pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_SMOS
