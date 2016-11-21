      PROGRAM BUFR_SCREEN_TMI_1d
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRD
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input TMI satellite data 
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
!     19-Sep-2012  Alan Geer      Change land threshold to avoid deep convection appearing as land 
!     21-Oct-2014  Alan Geer      Make azimuth angle calculation more robust

      REAL    (KIND=JPRD), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRD) :: ZLAT, ZLON, ZDUM, ZT10H, ZANG
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: ISENS, IOFF
      LOGICAL             :: LREJECT    
      INTEGER (KIND=JPIM) :: I_IN, I_OUT

!     Satellite azimuth angle calc.
      INTEGER (KIND=JPIM),PARAMETER :: SCANNUM=104  ! TMI
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: LAT_SCAN(SCANNUM)
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: LON_SCAN(SCANNUM)
      REAL    (KIND=JPRD),DIMENSION(SCANNUM) :: AZM_SCAN(SCANNUM)
      INTEGER (KIND=JPIM) :: ICOUNT, JRET

#include "obs_az_ang_cal_conic.h"

!*   Allocate Bufr arrays
      CALL BUFR_ALLOC

!*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 6
      
      KDLEN = 3
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN

      ! Even TMI FOVs contain missing data in all but channels 8 & 9,
      ! so thinning is done on odd FOVs only. Therefore need even
      ! thinning parameter.
      IF(MOD(I_FOV_THIN,2)==1)THEN
        I_FOV_THIN = I_FOV_THIN + 1
        PRINT*, 'WARNING: Resetting FOV thinning to ',I_FOV_THIN
      ENDIF
      PRINT*, 'TMI thinning parameters used:',I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'tmi_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'tmi_bufr.full','R',IRET)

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
              
              IF (JERR == 0 .and. KSUP(6) == SCANNUM*2) THEN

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
                 ICOUNT = 0
                 DO IK = 1, KSUP (6)
                   IOFF = (IK-1)*IEL
                   IFOV  = VALUES (IOFF+ 4)
                   IF( MOD (IFOV ,2 ) == 1 ) THEN
                     ICOUNT=ICOUNT + 1
                     LAT_SCAN(ICOUNT)  = VALUES (IOFF+11)
                     LON_SCAN(ICOUNT)  = VALUES (IOFF+12)
                     IF(LON_SCAN(ICOUNT)<0.d0) LON_SCAN(ICOUNT)=LON_SCAN(ICOUNT)+360.d0
                   ENDIF
                 END DO
                 CALL obs_az_ang_cal_conic(LAT_SCAN,LON_SCAN,AZM_SCAN,SCANNUM,JRET)
                 IF (JRET == 0) THEN

                   ICOUNT = 0
  
                   DO IK = 1, KSUP (6)
                      IOFF = (IK-1)*IEL

                      ISAT  = VALUES (IOFF+ 1)
                      IFOV  = VALUES (IOFF+ 4)
                      ISCAN = VALUES (IOFF+ 3)
        
                      ZLAT  = BUFR_ROUND(VALUES (IOFF+11))
                      ZLON  = BUFR_ROUND(VALUES (IOFF+12))
                      ZT10H = VALUES (IOFF+24)
                      ZANG  = VALUES (IOFF+14) ! sat zenith angle in degrees
        
                      IF( MOD (IFOV ,2 ) == 1 ) THEN
                        ICOUNT=ICOUNT + 1
                        VALUES (IOFF+2) = AZM_SCAN(ICOUNT)*100.d0 ! use orbit number for azimuth angle storage
                      END IF

  !* Map rogue satellite ID to WMO standard
                      IF( ISAT == 1022 ) VALUES (IOFF+ 1) = 282
  !* Check for sensible brightness temperatures
                      IF( ANY( VALUES(IOFF+20:IOFF+52:4) > 350. .OR.  &
                      &        VALUES(IOFF+20:IOFF+52:4) <  50. )  .AND. &
                      &   MOD (IFOV ,2 )          == 1 ) THEN
                        LREJECT=.TRUE.
                        PRINT*, 'Bad TMI radiance(s):',VALUES(IOFF+20:IOFF+52:4)
                      ELSE
                        LREJECT=.FALSE.
                      END IF     
  !* Check for sensible lat/lon, thinning, and reject data          
  ! Even TMI FOVs contain missing data in all but channels 8 & 9,
  ! so thinning is done on odd FOVs only.
                      IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                      &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                      &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                      &   MOD (IFOV+1, I_FOV_THIN ) == 0        .AND. &
                      &   MOD (IFOV ,2 )          == 1          .AND. &
                      &   ZT10H < 240.0                         .AND. & ! Simple Ocean Check
                      &   .NOT. LREJECT  ) THEN   
            
                          ! Copy this observation into the output message. Testing showed 
                          ! that the copying of the mostly empty and very large VALUES 
                          ! array was by far the slowest part of this code. For speed we 
                          ! copy only the part actually containing data elements. 
                          I_IN      = (IK-1)*IEL + 1
                          I_OUT     = I_SUBSET*KTDEXL + 1  
                          ZVALUES (I_OUT : I_OUT+KTDEXL-1) = VALUES (I_IN : I_IN+KTDEXL-1)                

                          I_SUBSET = I_SUBSET + 1                    
                      ENDIF
                  ENDDO   ! DO IK = 1, KSUP (6)  One scan!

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
      WRITE (*,*) 'End of TMI pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      END PROGRAM BUFR_SCREEN_TMI_1d
