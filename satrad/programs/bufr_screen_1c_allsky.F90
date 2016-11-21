      PROGRAM BUFR_SCREEN_1C_ALLSKY        
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRD
!      USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen AMSUA satellite data for all-sky assimilation  
!
!     METHOD
!     ------
!     Decode input bufr file - screen/thin data and recode output bufr filE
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
!     MODS
!     ----     
! 
!     03-Aug-2007   Alan Geer     Increase speed 8x  

      REAL    (KIND=JPRD), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      REAL    (KIND=JPRD), DIMENSION (7)      :: ZTB
      REAL    (KIND=JPRD), DIMENSION (241:249,7,64) :: ZSCANBIAS
      
      REAL    (KIND=JPRD) :: ZLAT, ZLON
      INTEGER (KIND=JPIM) :: ISSMI_LINE_THIN, ISSMI_FOV_THIN, ISSMI_DTLIM
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: I_IN, I_OUT

!* open file containing original bufr data.
      CALL BUFR_ALLOC
      IRET = 0 
      CALL PBOPEN (IUNIT ,'bufr.pre.amsua_allsky','R',IRET)
      CALL PBOPEN (IOUNIT,'bufr.amsua_allsky','W',IRET)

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
                 IF(IERR.NE.0) CALL EXIT(2)
            

                 CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
                 IF (JERR /= 0) CALL EXIT (2)

                 I_SUBSET = 0

                 DO IK = 1, KSUP (6)

                   IFOV=NINT( VALUES((IK-1)*IEL+12) )
	           ZLAT=VALUES((IK-1)*IEL+22)
                    
                    IF (IFOV  <= 27     .AND. IFOV  >=      4 ) THEN     ! AJGDB    

                      ! Copy this observation into the output message. Testing showed 
                      ! that the copying of the mostly empty and very large VALUES 
                      ! array was by far the slowest part of this code. For speed we 
                      ! copy only the part actually containing data elements. 
                      I_IN      = (IK-1)*IEL + 1
                      I_OUT     = I_SUBSET*KTDEXL + 1  
                      ZVALUES (I_OUT : I_OUT+KTDEXL-1) = VALUES (I_IN : I_IN+KTDEXL-1)                

                      I_SUBSET = I_SUBSET + 1    
                
                   ENDIF
                ENDDO   

                IF (I_SUBSET > 0) THEN
                   KSEC3 (3) = I_SUBSET
                   CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                              &  KTDLEN, KTDLST, KDLEN, KDATA, KTDEXL,&
                              &  KVALS, ZVALUES, CVALS, KBUFL, KBUFR, JERR) 
                   IF(JERR.GT.0) CALL EXIT(2)
                   CALL PBWRITE (IOUNIT, KBUFR, KBUFL*4, IRET)
                ENDIF
             ELSE
                WRITE (*,*) 'Error in BUS012: ', JERR
                WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
             ENDIF
          ENDIF
      ENDDO
      WRITE (*,*) 'End of ATOVS 1C allsky pre-screening:', I_MESSAGE

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_1C_ALLSKY
