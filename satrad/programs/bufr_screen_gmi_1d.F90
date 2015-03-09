      PROGRAM BUFR_SCREEN_GMI_1d
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE BUFR_MODULE

      IMPLICIT NONE

#include "calc_azimuth.h"

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input GMI satellite data 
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

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)         
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM, ZT10H
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN, I_SWATH, NCHAN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE, I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN, IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: ISENS, IOFF
      LOGICAL             :: LREJECT    
      INTEGER (KIND=JPIM) :: I_IN, I_OUT

!     Satellite azimuth angle calc.
      REAL    (KIND=JPRB) :: LAT_SCAN
      REAL    (KIND=JPRB) :: LON_SCAN
      REAL    (KIND=JPRB) :: LAT_SPACECRAFT
      REAL    (KIND=JPRB) :: LON_SPACECRAFT
      REAL    (KIND=JPRB) :: DEG2RAD = 3.14159265359/180.0
      REAL    (KIND=JPRB), ALLOCATABLE :: ZTB(:)
      INTEGER (KIND=JPIM), ALLOCATABLE :: IQUALITY(:)

      CHARACTER(LEN=1)    :: SWATH

      !*   Allocate Bufr arrays
      CALL BUFR_ALLOC

      !*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 6
      I_SWATH = 1
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN
      READ (5,*) I_SWATH

      PRINT*, 'GMI thinning parameters used:',I_LINE_THIN, I_FOV_THIN, I_SWATH

      WRITE(SWATH,'(i1)') I_SWATH

      !* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'gmi'//SWATH//'_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'gmi'//SWATH//'_bufr.full','R',IRET)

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
                    LREJECT=.FALSE.

                    ISAT  = VALUES (IOFF+ 1)
                    IFOV  = IK ! Assume FOV is subset number (1 scanline per message)
                    ! fov/scanpos stored in second COORDINATES SIGNIFICANCE field
                    VALUES (IOFF+18) = IFOV
                    ISCAN = VALUES (IOFF+ 10)   
                    ZLAT  = BUFR_ROUND(VALUES (IOFF+19))
                    ZLON  = BUFR_ROUND(VALUES (IOFF+20))
                    ICHAN = VALUES (IOFF+21) ! Number of channels

                    IF (I_SWATH == 1) THEN
                      ! 10 GHz is only in swath 1
                      ZT10H = VALUES (IOFF+33)
                    ELSE
                      ! Easy land/sea discrimination not possible in S2
                      ZT10H = 200.0_JPRB
                    ENDIF

                    IF( .NOT. ALLOCATED(ZTB) ) THEN
                      NCHAN=ICHAN
                      ALLOCATE(ZTB(NCHAN),IQUALITY(NCHAN))
                    ELSE
                      IF( NCHAN /= ICHAN) THEN
                        LREJECT=.TRUE.
                      ENDIF
                    ENDIF

                    ! Satellite azimuth angle calculation
                    LAT_SCAN  = DEG2RAD*ZLAT
                    LON_SCAN  = ZLON
                    IF(LON_SCAN<0.d0) LON_SCAN=LON_SCAN+360.d0
                    LON_SCAN = DEG2RAD*LON_SCAN
                    LAT_SPACECRAFT = DEG2RAD*VALUES (IOFF+4)
                    LON_SPACECRAFT = DEG2RAD*VALUES (IOFF+5)
                    ! Azimuth stored in COORDINATES SIGNIFICANCE field
                    VALUES (IOFF+3) = CALC_AZIMUTH(LAT_SCAN,LON_SCAN,LAT_SPACECRAFT,LON_SPACECRAFT)  ! PWL    

                    ! Extract TBs and quality flag for checking
                    DO IC = 1, NCHAN  
                      ZTB(IC)      = VALUES (IOFF+27+(IC-1)*6)
                      IQUALITY(IC) = VALUES (IOFF+24+(IC-1)*6)
                    ENDDO

                    !* Check for sensible brightness temperatures
                    IF( ANY( ZTB > 350. .OR. ZTB <  50. ) ) THEN
                      LREJECT=.TRUE.
                      PRINT*, 'Bad GMI radiance(s):',ZTB
                      PRINT*, 'PWL MESSAGE, SUBSET',I_MESSAGE,IK
                    END IF     

                    !* Check for sensible brightness temperatures
                    IF( ANY( IQUALITY /= 0 ) ) THEN
                      LREJECT=.TRUE.
                      PRINT*, 'Bad GMI quality flag(s)'
                    END IF   

                    IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                    &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                    &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                    &   MOD (IFOV, I_FOV_THIN ) == 0          .AND. &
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
   
                   ! Delayed data replication factors are a nightmare... but we can generate 
                   ! what we need to put in the KDATA array by scanning the data elements
                   ! names in the expanded array (inspired by screen_1c.F90)
                   KDLEN=0
                   DO IC=1,IEL
                     IF(KTDEXP(IC).EQ.031001 .OR. KTDEXP(IC).EQ.031002) THEN
                       KDLEN=KDLEN+1
                       KDATA(KDLEN)=NINT(VALUES(IC))
                     ENDIF
                   ENDDO
                   IF(KDLEN.EQ.0) KDLEN=3
		   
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
      WRITE (*,*) 'End of GMI pre-screening:', I_MESSAGE, '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)

      IF (ALLOCATED(ZTB))      DEALLOCATE(ZTB)
      IF (ALLOCATED(IQUALITY)) DEALLOCATE(IQUALITY)
     
      STOP
      END PROGRAM BUFR_SCREEN_GMI_1d
