      PROGRAM BUFR_SCREEN_SSMI_1D        
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRD
!      USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input ssmi satellite data   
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
!     17-Apr-2010  R. El Khatib   dynamic allocation for bufr arrays
!     11-Feb-2014   Alan Geer     Azimuth angle computation
!     21-Oct-2014   Alan Geer     Azimuth angle more robust to data quality issues

      REAL    (KIND=JPRD), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      REAL    (KIND=JPRD), DIMENSION (7)      :: ZTB
      REAL    (KIND=JPRD), DIMENSION (241:249,7,64) :: ZSCANBIAS
      
      REAL    (KIND=JPRD) :: ZLAT, ZLON
      INTEGER (KIND=JPIM) :: ISSMI_LINE_THIN, ISSMI_FOV_THIN, ISSMI_DTLIM
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: I_IN, I_OUT

!     Satellite azimuth angle calc.
      INTEGER (KIND=JPIM),PARAMETER :: SCANNUM=64  ! SSMI
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: LAT_SCAN(SCANNUM)
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: LON_SCAN(SCANNUM)
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: AZM_SCAN(SCANNUM)
      INTEGER (KIND=JPIM) :: IAZ, IOFF, JRET

#include "obs_az_ang_cal_conic.h"

!*   Allocate Bufr arrays
      CALL BUFR_ALLOC

!* get scan-bias data (241:F-8 ...249:F-16)
      OPEN (10, FILE = 'scanbias.ssmi', FORM = 'FORMATTED', STATUS = 'OLD')  
      DO ISAT = 241, 249
         DO ICHAN = 1, 7
            READ (10,*) II, JJ, ZSCANBIAS (ISAT,ICHAN,:)
         ENDDO
      ENDDO
      CLOSE (10)
      WRITE (*,*) 'Read SSM/I scan-bias corrections'

!*  set parameters for pre-screening
      ISSMI_LINE_THIN = 5
      ISSMI_FOV_THIN  = 5
      ISSMI_DTLIM     = 100
      
      READ (5,*) ISSMI_LINE_THIN, ISSMI_FOV_THIN, ISSMI_DTLIM
      IUNIT = 1
      IOUNIT = 2
      KDLEN = 3

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'ssmibufr.psc','W',IRET)
      CALL PBOPEN (IUNIT ,'ssmibufr.full'  ,'R',IRET)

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
              
              IF (JERR == 0 .AND. KSUP (6) == SCANNUM) THEN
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
                 CALL obs_az_ang_cal_conic(LAT_SCAN,LON_SCAN,AZM_SCAN,SCANNUM,JRET,USER_EPSILON=5.E-6_JPRD)
                 IF (JRET == 0) THEN 

                   DO IK = 1, KSUP (6)
                      IOFF = (IK-1)*IEL
                      ZLAT  = BUFR_ROUND(VALUES (IOFF+11))
                      ZLON  = BUFR_ROUND(VALUES (IOFF+12))
                      IFOV  = VALUES (IOFF+ 4)
                      IF(BUFR_VALID_DATA(VALUES(IOFF+ 3))) THEN
                        ISCAN = VALUES (IOFF+ 3)
                      ELSE
                        ISCAN = 0 ! Will cause rejection of this subset
                      ENDIF
                      ISAT  = VALUES (IOFF+ 1)
                      ISFC  = VALUES (IOFF+24)
                      
                      DO IC = 1, 7  
                        ZTB (IC) = VALUES (IOFF+15+(IC-1))
                        VALUES (IOFF+15+(IC-1)) = ZTB (IC) - ZSCANBIAS (ISAT,IC,IFOV)
                      ENDDO

                      ! Store the computed azimuth angle in "orbit number" field 
                      VALUES (IOFF+2) = AZM_SCAN(IK)
 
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
                      
                      IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                      &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                      &   IFOV  <= 128    .AND. IFOV  >=      1 .AND. &
                      &   ISCAN <= 100000 .AND. ISCAN >=      1 .AND. &
                      &   ALL (ZTB (:) >= 50.0) .AND. ALL (ZTB (:) <= 350.0) .AND. &
                      &   (ISFC == 5)                           .AND. &   ! Ocean obs only
                      &   MOD (ISCAN,ISSMI_LINE_THIN) == 0      .AND. &
                      &   MOD (IFOV ,ISSMI_FOV_THIN ) == 0) THEN         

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
                  WRITE (*,*) 'Azimuth computation impossible (message, error)', I_MESSAGE, JRET
                ENDIF
             ELSE
                WRITE (*,*) 'Error in BUS012: ', JERR
                WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
             ENDIF
          ENDIF
      ENDDO
      WRITE (*,*) 'End of SSM/I 1D-Var pre-screening:', I_MESSAGE

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_SSMI_1D
