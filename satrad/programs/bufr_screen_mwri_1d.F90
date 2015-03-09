      PROGRAM BUFR_SCREEN_MWRI_1d
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!     USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input FY3A MWRI satellite data 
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
!     MODS
!     ----     
! 
!     25-Feb-2009   Qifeng Lu     for FY3A MWRI  
!     28-Aug-2014   Qifeng Lu     for FY3C MWRI

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      INTEGER(KIND=JPIM) :: IWLEN
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM, ZT10H
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: NCHAN, ISENS, IOFF, IHOUR, IORB
      INTEGER (KIND=JPIM) :: I_IN, I_OUT
      LOGICAL             :: LREJECT    

    
!*  set parameters for pre-screening
      CALL BUFR_ALLOC
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 5
      
      NCHAN = 10
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'mwri_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'mwri_bufr.full','R',IRET)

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
               IEL = KELEM
               IF(KSUP(6)>1)THEN
                 IEL=KVALS/KSUP(6)
                 IF(IEL > KELEM) IEL=KELEM
               ENDIF
                     
                 CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                            & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)
                 IF(IERR.NE.0) CALL EXIT(2)

                 CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)

                 IF (JERR /= 0) CALL EXIT (2)

                 I_SUBSET = 0

                 DO IK = 1, KSUP (6)
                   IOFF = (IK-1)*IEL
 
                    ISAT  = VALUES (IOFF+ 3)
                    ISENS = VALUES (IOFF+ 4)
                    IORB  = VALUES (IOFF+ 5)
                    IHOUR = VALUES (IOFF+ 11)
                    IFOV  = VALUES (IOFF+7)
                    ISCAN = VALUES (IOFF+6)
                    ZT10H = VALUES (IOFF+30)
      
                    ZLAT  = BUFR_ROUND(VALUES (IOFF+14))
                    ZLON  = BUFR_ROUND(VALUES (IOFF+15))

!* Check for sensible brightness temperatures
                    IF( ANY( VALUES(IOFF+26:IOFF+62:4) > 350. .OR.  &
                    &        VALUES(IOFF+26:IOFF+62:4) <  50. ) ) THEN

                      LREJECT=.TRUE.
                      PRINT*, 'Bad MWRI radiance(s):',VALUES(IOFF+26:IOFF+62:4)
                    ELSE
                      LREJECT=.FALSE.
                    END IF

!* Check data validity                    
                    IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                    &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                    &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                    &   MOD (IFOV ,I_FOV_THIN ) == 0          .AND. &
                    &   ZT10H < 240.0                         .AND. & ! Simple Ocean Check
                    &   .NOT. LREJECT  ) THEN   
          
                        ! Copy this observation into the output message. Testing showed 
                        ! that the copying of the mostly empty and very large VALUES 
                        ! array was by far the slowest part of this code. For speed we 
                        ! copy only the part actually containing data elements. 
                        I_IN      = (IK-1)*IEL + 1
                        I_OUT     = I_SUBSET*KTDEXL + 1  
                        ZVALUES (I_OUT : I_OUT+KTDEXL-1) = &
                          &  VALUES (I_IN : I_IN+KTDEXL-1)                

                        I_SUBSET = I_SUBSET + 1   
                 
                    ENDIF
                ENDDO   

                IF (I_SUBSET > 0) THEN
                   KSEC3 (3) = I_SUBSET

                   KDATA(1)=0
                   KDATA(2)=0
                   KDATA(3)=0
                   IWLEN=0
                   DO IK=1,KTDEXL
                    IF(KTDEXP(IK).EQ.031001 .OR. KTDEXP(IK).EQ.031002) THEN
                    IWLEN=IWLEN+1
                    KDATA(IWLEN)=NINT(ZVALUES(IK))
                    ENDIF
                   ENDDO
                   IF(IWLEN.EQ.0) IWLEN=3

                   JERR=0
                   CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                        &  KTDLEN, KTDLST, IWLEN, KDATA, KTDEXL,&
                        &  KVALS, ZVALUES, CVALS, KBUFL, KBUFR, JERR) 

                   IF(JERR.GT.0) CALL EXIT(2)
                   IRET=0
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
      WRITE (*,*) 'End of MWRI pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_MWRI_1d


