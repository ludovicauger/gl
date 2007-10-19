SUBROUTINE DECODEGRIB(NOMFIC,PLON,PLAT,PSEV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
!
!     Purpose.
!     --------
!
!     Read SEVIRI GRIB file via GRIBEX
!
!     Externals.
!     ----------
!
!     GRIBEX
!     PBOPEN
!     PBGRIB
!     PBCLOSE
!
!     Reference.
!     ----------
!
!     WMO Manual on Codes for GRIB definition.
!     WMO Publication No. 9, Volume B, for grid catalogue numbers.
!
!     See accessing GRIB and BUFR data for a description of the subroutines
!     PBOPEN, PBGRIB and PBCLOSE.
!
!     Author.
!     ---------
!
!     A. Trojakova  2006/10/03  following grdemo.F

!     -----------------------------------------------------------------
!
!     Arrays are dimensioned to accommodate GRIB with 1150 lon and 700 lat.
!
INTEGER, PARAMETER :: JPACK=1200000
INTEGER, PARAMETER :: JPBYTES=4
!                        `---> The number of bytes in an INTEGER
!
!     Integer arguments for GRIBEX call
!
INTEGER (KIND=JPIM) :: KSEC0(2)
INTEGER (KIND=JPIM) :: KSEC1(1024)
INTEGER (KIND=JPIM) :: KSEC2(1024)
INTEGER (KIND=JPIM) :: KSEC3(2)
INTEGER (KIND=JPIM) :: KSEC4(512)
!
!     Floating point arguments for GRIBEX call
!
REAL (KIND=JPRB) :: PSEC2(512)
REAL (KIND=JPRB) :: PSEC3(2)
REAL (KIND=JPRB) :: PSEC4(JPACK*5)
!
!     Array for the GRIB product
!
INTEGER (KIND=JPIM) :: KGRIB(JPACK)
!
INTEGER (KIND=JPIM) :: FILE, JCOUNT, KLENG, LENOUT
INTEGER (KIND=JPIM) :: KLENP, KRET, KWORD
INTEGER (KIND=JPIM) :: I,J,K,II,KPARAM

! 17 products should be read from one GRIB file
INTEGER, PARAMETER :: NPARAM=17

INTEGER (KIND=JPIM) :: PLON,PLAT
REAL (KIND=JPRB) :: PSEV(PLON,PLAT,NPARAM)

! name of input GRIB file
CHARACTER(len=13),  INTENT(IN)    :: NOMFIC
!
!     Open the data file
!
CALL PBOPEN( FILE,trim(NOMFIC), 'r', KRET)
IF( KRET.NE.0 ) THEN
   WRITE (*, *) 'DECODEGRIB: Return code from PBOPEN = ',KRET
   CALL PBCLOSE(FILE, KRET)
   STOP 'Fault in PBOPEN'
ENDIF
!
!     Loop through GRIB products in the file.
!
JCOUNT = 0
!
   50 CONTINUE
!
!       Increment count of products.
!
   JCOUNT = JCOUNT + 1
!
!       Read the GRIB-coded field into KGRIB.
!
   KLENG = JPACK*JPBYTES
   CALL PBGRIB( FILE, KGRIB, KLENG, LENOUT, KRET )
   IF( KRET.LT.0 ) THEN
     IF( KRET.EQ.-1 ) THEN
        WRITE (*,*) 'DECODEGRIB: End of file.'
        WRITE (*,*) 'DECODEGRIB: Number of products in grib file =',(JCOUNT-1)
        CALL PBCLOSE(FILE, KRET)
        RETURN 
     ELSE
        WRITE (*, *) 'DECODEGRIB: Return code from PBGRIB = ',KRET
        WRITE (*, *) 'DECODEGRIB: after ', JCOUNT,' products.'
        CALL PBCLOSE(FILE, KRET)
        STOP 'Fault in PBGRIB'
     ENDIF
   ENDIF
   WRITE (*,*) 'DECODEGRIB: Return length from PBGRIB = ',LENOUT
!
!       Decode (unpack) entire GRIB message.
!
   KLENG = (LENOUT+JPBYTES-1)/JPBYTES
   KLENP = JPACK*5
   KRET = 1
   CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4, &
       &                   PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
!
!       Check return code.
!
   WRITE (*,*) 'DECODEGRIB: GRIBEX return code = ',KRET
   IF( KRET.GT.0 ) THEN
     STOP 'DECODEGRIB: Error in GRIBEX '
   ENDIF
   WRITE(*,*) "KSEC1(6)=",KSEC1(6),"KSEC1(8)=",KSEC1(8)
   ! KSEC1(6) and KSEC1(8) defines product of GRIB file
   ! and their values are harcoded in to_grib.F90
   IF ((KSEC1(6).EQ.1).AND.(KSEC1(8).EQ.39)) THEN
     KPARAM=1
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.62)) THEN
     KPARAM=2
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.73)) THEN
     KPARAM=3
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.87)) THEN
     KPARAM=4
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.97)) THEN
     KPARAM=5
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.108)) THEN
     KPARAM=6
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.120)) THEN
     KPARAM=7
   ELSEIF ((KSEC1(6).EQ.1) .AND. (KSEC1(8).EQ.134)) THEN
     KPARAM=8
   ELSEIF (KSEC1(6).EQ.2 ) THEN
     KPARAM=9
   ELSEIF (KSEC1(6).EQ.3 ) THEN
     KPARAM=10
   ELSEIF (KSEC1(6).EQ.4 ) THEN
     KPARAM=11
   ELSEIF (KSEC1(6).EQ.5 ) THEN
     KPARAM=12
   ELSEIF (KSEC1(6).EQ.6 ) THEN
     KPARAM=13
   ELSEIF (KSEC1(6).EQ.7 ) THEN
     KPARAM=14
   ELSEIF (KSEC1(6).EQ.8 ) THEN
     KPARAM=15
   ELSEIF (KSEC1(6).EQ.9 ) THEN
     KPARAM=16
   ELSEIF (KSEC1(6).EQ.10 ) THEN
     KPARAM=17
   ELSE
    WRITE(*,*) "Wrong data"
    STOP 'Wrong data'
   ENDIF
   ! create predefined PSEV array for bator_decodgrib
   II=1
   DO J=1,PLAT
     DO I=1,PLON
       PSEV(I,J,KPARAM)=PSEC4(II)
       II=II+1
     ENDDO
   ENDDO
!
!       Go round again for the next GRIB message.
!
GOTO 50
!
END SUBROUTINE DECODEGRIB
