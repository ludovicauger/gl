      PROGRAM BUFR_SCREEN_SSMIS_1d
      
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
!     25-Aug-2009   W. Bell       Remove fov offset (fov -270) for UPP data &
!                                 remove rain flag check
!     17-Apr-2010  R. El Khatib   dynamic allocation for bufr arrays
!     01-Feb-2013  F. Baordo     "I_ZSURF" introduced to discriminate surface type  
!     11-Feb-2014  M. Kazumori    Azimuth angle computation
!     21-Oct-2014  A. Geer        Make azimuth more robust to bad BUFR

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM ,ZSURF, ZRAIN
      INTEGER  IY,IM,ID,IH,IMN,IDAY,ITIME
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN, I_ZSURF
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: NCHAN, ISENS, IOFF,  IORB
      INTEGER (KIND=JPIM) :: I_IN, I_OUT, JRET
    
!     Satellite azimuth angle calc.
      INTEGER (KIND=JPIM),PARAMETER :: SCANNUM=60  ! SSMIS from UK MetOffice
      REAL    (KIND=JPRB),DIMENSION(SCANNUM) :: LAT_SCAN(SCANNUM)
      REAL    (KIND=JPRB),DIMENSION(SCANNUM) :: LON_SCAN(SCANNUM)
      REAL    (KIND=JPRB),DIMENSION(SCANNUM) :: AZM_SCAN(SCANNUM)
      INTEGER (KIND=JPIM) :: IAZ

#include "obs_az_ang_cal_conic.h"

!*   Allocate Bufr arrays
      CALL BUFR_ALLOC

!*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 5
      
      NCHAN = 12
      KDLEN = 3
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN, I_ZSURF
      print   *, ' ssmis  thinning ', I_LINE_THIN, I_FOV_THIN, I_ZSURF

     IF ( I_ZSURF == 0 ) THEN
         print *, ' I_ZSURF input: ', I_ZSURF
         print *, ' Considering land as surface type'
     ELSE IF ( I_ZSURF == 5 ) THEN
         print *, ' I_ZSURF input: ', I_ZSURF
         print *, ' Considering ocean as surface type'
     ELSE IF ( I_ZSURF == 3 ) THEN
         print *, ' I_ZSURF input: ', I_ZSURF
         print *, ' Considering ice or possible ice as surface type'
     ELSE
         print *, ' I_ZSURF input (!=0 AND !=5): ', I_ZSURF
         print *, ' Considering ocean as surface type (default)'
         I_ZSURF = 5  
     ENDIF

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
              
              IF (JERR == 0 .and. KSUP(6) == SCANNUM) THEN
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

                 ! Satellite azimuth calc.
                 DO IK = 1, KSUP (6)
                   IOFF = (IK-1)*IEL
                   LAT_SCAN(IK)  = VALUES (IOFF+11)
                   LON_SCAN(IK)  = VALUES (IOFF+12)
                   IF(LON_SCAN(IK)<0.d0) LON_SCAN(IK)=LON_SCAN(IK)+360.d0
                 END DO
                 CALL obs_az_ang_cal_conic(LAT_SCAN,LON_SCAN,AZM_SCAN,SCANNUM,JRET)
                 IF(JRET == 0) THEN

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
                      IFOV  = VALUES (IOFF+10) 

! Fix for too large values of VALUES
                      IF(VALUES (IOFF+9) > 1.0E9_JPRB)THEN
                        write(0,*)'Scanline number missing in bufr file:',VALUES (IOFF+9), I_MESSAGE, IK
                        ISCAN=-99999_JPRB
                      ELSE
                        ISCAN = VALUES (IOFF+ 9)
                      ENDIF
        
                      ZLAT  = BUFR_ROUND(VALUES (IOFF+11))
                      ZLON  = BUFR_ROUND(VALUES (IOFF+12))
                      ZSURF = VALUES (IOFF+13)
                      ZRAIN = VALUES (IOFF+14)

                      ! Store the computed zenith angle
                      DO IAZ=0,27   
                        VALUES (IOFF+151+IAZ*4) = AZM_SCAN(IK)
                      END DO

! ZRAIN : Combination Flag for Rain or Solar Intrusions
! ZRAIN = 1  :  either rain or solar intrusion or both
! ZRAIN = 0  :  neither rain nor solar intrusion

                      IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                        &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                        &   ISCAN /= -99999_JPRB .AND. &
                        &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                        &   MOD (IFOV ,I_FOV_THIN ) == 0) THEN   
 
! Surface Flag Codes (013040)
! 0 : Land
! 1 : Reserved
! 2 : Near Coast
! 3 : Ice
! 4 : Possible Ice
! 5 : Ocean
! 6 : Coast
! 7-14 : Reserved
! 7 : Missing Value    

                      IF ( ZSURF == I_ZSURF .OR. ((I_ZSURF==3) .AND. (ZSURF==4)) ) THEN  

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
                  WRITE(*,*) 'AZIMUTH ANGLE CALCULATION FAILED (MESSAGE, ERROR):', I_MESSAGE, JRET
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
      END PROGRAM BUFR_SCREEN_SSMIS_1d
