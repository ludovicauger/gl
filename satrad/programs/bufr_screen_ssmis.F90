      PROGRAM BUFR_SCREEN_SSMIS   
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!     USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input SSMIS satellite data 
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
!     03-Aug-2007   Alan Geer     Increase speed 8x  
!     17-Apr-2010  R. El Khatib   dynamic allocation for bufr arrays

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM ,ZSURF, ZRAIN
      INTEGER  IY,IM,ID,IH,IMN,IDAY,ITIME
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: NCHAN, ISENS, IOFF,  IORB
      INTEGER (KIND=JPIM) :: I_IN, I_OUT
    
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
      print   *, ' ssmis  thinning ', I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'ssmis_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'ssmis_bufr.full','R',IRET)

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
!        print * ,'  message packing ',I_MESSAGE ,KSUP (6)
                 DO IK = 1, KSUP (6)
                    IOFF = (IK-1)*IEL
  
                    ISAT  = VALUES (IOFF+ 1)
                    ISENS = 10
                    IY   = VALUES (IOFF+ 3)
                    IM    = VALUES (IOFF+ 4)
                    ID    = VALUES (IOFF+ 5)
                    IH    = VALUES (IOFF+ 6)
                    IMN   = VALUES (IOFF+ 7)
                    IDAY  = IY*10000 +IM*100 + ID - 20000000
                    ITIME = IH*10000 + IMN*100
                    IFOV  = VALUES (IOFF+10) -270
                    VALUES (IOFF+10) = IFOV
                    VALUES (IOFF+10) = IFOV
                    ISCAN = VALUES (IOFF+ 9)
      
                    ZLAT  = VALUES (IOFF+11)
!                   VALUES (IOFF+246) = ZLAT
                    ZLON  = VALUES (IOFF+12)
!                   VALUES (IOFF+247) = ZLON
                    ZSURF = VALUES (IOFF+13)
                    ZRAIN = VALUES (IOFF+14)
!       print * ,ISAT,ISENS, IORB, IHOUR,  IFOV,   ISCAN,ZLAT , ZLON,   ZSURF,   ZRAIN 
!* Check data validity                    

! ZRAIN : Combination Flag for Rain or Solar Intrusions
! ZRAIN = 1  :  either rain or solar intrusion or both
! ZRAIN = 0  :  neither rain nor solar intrusion

                  IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                    &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                    &   ZRAIN                   == 0.         .AND. &
                    &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                    &   MOD (IFOV ,I_FOV_THIN ) == 0) THEN   
    
                     IF( ZSURF  <  6.  )THEN
                        if(J_SUBSET .lt. 5 ) &
                          & write( 6,'(5i10,62f12.2)')J_SUBSET, isat,iday,ih,itime,iscan,ifov,zlat,zlon,zsurf,zrain
          
                        ! Copy this observation into the output message. Testing showed 
                        ! that the copying of the mostly empty and very large VALUES 
                        ! array was by far the slowest part of this code. For speed we 
                        ! copy only the part actually containing data elements. 
                        I_IN      = (IK-1)*IEL + 1
                        I_OUT     = I_SUBSET*KTDEXL + 1  
                        ZVALUES (I_OUT : I_OUT+KTDEXL-1) = VALUES (I_IN : I_IN+KTDEXL-1)                

                        I_SUBSET = I_SUBSET + 1                    
                      ENDIF

                   ENDIF
                ENDDO   

!       print * ,'  out message packingsubset no  ',I_SUBSET 

                IF (I_SUBSET > 0) THEN
                   KSEC3 (3) = I_SUBSET
                   CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                              &  KTDLEN, KTDLST, KDLEN, KDATA, KTDEXL,&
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
      WRITE (*,*) 'End of SSMIS  pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_SSMIS 
