      PROGRAM BUFR_SCREEN_AMSRE   
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!     USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input AMSR-E satellite data 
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
!     AUTHOR.
!     -------
!      

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC, IE
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: NCHAN, ISENS, IOFF, IHOUR, IORB
      LOGICAL             :: LREJECT    

!*   Allocate Bufr arrays
      CALL BUFR_ALLOC
    
!*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 5
      
      NCHAN = 12
      KDLEN = 3
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'amsre_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'amsre_bufr.full','R',IRET)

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

                 I_SUBSET = 0

                 DO IK = 1, KSUP (6)
		    IOFF = (IK-1)*IEL
		 	 
                    ISAT  = VALUES (IOFF+ 1)
                    ISENS = VALUES (IOFF+ 2)
                    IORB  = VALUES (IOFF+ 3)
                    IHOUR = VALUES (IOFF+ 7)
                    IFOV  = VALUES (IOFF+37)
                    ISCAN = VALUES (IOFF+13)
      
                    ZLAT  = VALUES (IOFF+11)
                    ZLON  = VALUES (IOFF+12)

!* Check for sensible brightness temperatures
!                    IF( ANY( VALUES(IOFF+41:IOFF+85:4) > 350. .OR.  &
!                    &        VALUES(IOFF+41:IOFF+85:4) <  50. ) ) THEN
                    IF( ANY( VALUES(IOFF+41:IOFF+77:4) > 350. .OR.  &
                    &        VALUES(IOFF+41:IOFF+77:4) <  50. ) ) THEN
                      LREJECT=.TRUE.
                      PRINT*, 'Bad AMSRE radiance(s):',VALUES(IOFF+41:IOFF+85:4)
                    ELSE
                      LREJECT=.FALSE.
                    END IF     

!* Check data validity                    
                    IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                    &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                    &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                    &   MOD (IFOV ,I_FOV_THIN ) == 0          .AND. &
                    &   .NOT. LREJECT  ) THEN   
		    
!* Swap v/h channels (should be fixed in original BUFR-file creation)		    
                        DO ICHAN = 1, NCHAN, 2 
			   ZDUM = VALUES (IOFF+41+(ICHAN-1)*4)
			   VALUES (IOFF+41+(ICHAN-1)*4) = VALUES (IOFF+41+(ICHAN  )*4)
			   VALUES (IOFF+41+(ICHAN  )*4) = ZDUM			  
                        ENDDO
		          
                        DO IE = 1, IEL
                           ZVALUES (I_SUBSET*IEL+IE)=VALUES((IK-1)*IEL+IE)
                        ENDDO
                        I_SUBSET = I_SUBSET + 1                    
                    ENDIF
                ENDDO   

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
      WRITE (*,*) 'End of AMSR-E pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_AMSRE
