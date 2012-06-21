SUBROUTINE CORGLOB(PDG)

!**** *CORGLOB*  - Global mean of the correlations

!     Purpose.
!     --------
!           Characterization of the correlations

!**   Interface.
!     ----------
!        *CALL* *CORGLOB(PDG:input)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) correl matrix

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       1. Global statistics of matrix
!       2. Histogram of coefficients
!       3. Composit with respect to distance with min,mean and max
!        of correlations

!     Externals.
!     ----------
!        COVANG

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-11 Francois Bouttier
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI      ,RA


IMPLICIT NONE


!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPDIST

PARAMETER(JPDIST=1000)
REAL_B :: PDG(NDLON,NDGL,NDLON,NDGL)
REAL_B :: ZCOR(0:JPDIST,5)
INTEGER_M :: ITOTAL(0:JPDIST)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IR, ITOT, J1, J2, J3, J4, JCLAS, JNOMB, JR

!     LOCAL REAL SCALARS
REAL_B :: ZB, ZCOSA, ZDEC, ZDIS, ZECT, ZMAJO, ZMAX,&
          &ZMEAN, ZMIN, ZMINO, ZRMS, ZSUM, ZSUM2, ZZTOP

!     ---------------------------------------------------------------
!*       1. Min,mean,rms,max,stddev of matrix
!           ---------------------------------

WRITE(NULOUT,*) 'GLOBAL STATISTICS ON CORRELATIONS:'
ZMIN=1.E99_JPRB
ZSUM=_ZERO_
ZSUM2=_ZERO_
ZMAX=-1.E99_JPRB
DO J1=1,NDLON
  DO J2=1,NDGL
    DO J3=1,NDLON
      DO J4=1,NDGL
        ZB=PDG(J1,J2,J3,J4)
        IF (ZB < ZMIN) ZMIN=ZB
        ZSUM=ZSUM+ZB
        ZSUM2=ZSUM2+ZB*ZB
        IF (ZB > ZMAX) ZMAX=ZB
      ENDDO
    ENDDO
  ENDDO
ENDDO
ITOT=NDGL*NDLON*NDGL*NDLON
ZMEAN=ZSUM/REAL(ITOT,JPRB)
ZRMS=SQRT(ZSUM2/REAL(ITOT,JPRB))
ZECT=SQRT(ZSUM2/REAL(ITOT,JPRB)-ZMEAN*ZMEAN)
WRITE(NULOUT,*)'MIN        MEAN        RMS         MAX          STD DEV'
106 FORMAT(5(2X,G10.3))
WRITE (NULOUT,106) ZMIN,ZMEAN,ZRMS,ZMAX,ZECT
!     max absolute value for below
ZZTOP=ABS(ZMAX)
IF (ABS(ZMIN) > ZZTOP) ZZTOP=ABS(ZMIN)

!*      2. Histogram
!          ---------

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' HISTOGRAM OF SIGNED COEFFICIENTS :'
WRITE(NULOUT,*) ' START        STOP            POPULATION'
DO JCLAS=-20,19
!     definition of regular classes spanning (-1,1)
  ZMINO=REAL(JCLAS,JPRB)/20._JPRB
  ZMAJO=ZMINO+_ONE_/20._JPRB
  IF (JCLAS == 19) ZMAJO=ZMAJO*1.00001_JPRB
!     class definition ok.: now let's fill class (zmino,zmajo)
  JNOMB=0
  DO J1=1,NDLON
    DO J2=1,NDGL
      DO J3=1,NDLON
        DO J4=1,NDGL
          ZB=PDG(J1,J2,J3,J4)
          IF ((ZB >= ZMINO).AND.(ZB < ZMAJO)) JNOMB=JNOMB+1
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  WRITE(NULOUT,201) ZMINO,ZMAJO,JNOMB
  201 FORMAT(1X,F12.3,2X,F12.3,2X,I9)
ENDDO

!*      3. Composit of coefficients against distance r
!          -------------------------------------------

!     In fact it is an histogram with even diameter=distance step
WRITE(NULOUT,*) 'COMPOSIT OF CORREL AGAINST RADIUS'
DO JR=0,JPDIST
  ZCOR(JR,1)=_ZERO_
  ZCOR(JR,2)=1.E99_JPRB
  ZCOR(JR,3)=-1.E99_JPRB
  ITOTAL(JR)=0
ENDDO
DO J1=1,NDLON
  DO J2=1,NDGL
    DO J3=1,NDLON
      DO J4=1,NDGL
!     distance on the real untransformed sphere
        CALL COVANG(J1,J2,J3,J4,ZCOSA)
        ZDIS=RA*ACOS(ZCOSA)
!     class identification and updating
        IR=INT(ZDIS/(RA*RPI)*JPDIST+_HALF_)
        IF ((IR < 0).OR.(IR > JPDIST)) THEN
          WRITE(NULOUT,*)'**ERROR IN DISTANCE CALCULATION:DIST=',ZDIS
          CALL ABOR1('ERROR IN CORDIA, LOOP 306')
        ENDIF
        ZB=PDG(J1,J2,J3,J4)
        ZCOR(IR,1)=ZCOR(IR,1)+ZB
        IF (ZB < ZCOR(IR,2)) ZCOR(IR,2)=ZB
        IF (ZB > ZCOR(IR,3)) ZCOR(IR,3)=ZB
        ITOTAL(IR)=ITOTAL(IR)+1
      ENDDO
    ENDDO
  ENDDO
ENDDO
!        Now, print it sorted with increasing distance
WRITE(NULOUT,*)' DISTANCE      MEAN           MIN           MAX        POP'
DO JR=0,JPDIST
  IF (ITOTAL(JR) > 0) THEN
    ZMEAN=ZCOR(JR,1)/ITOTAL(JR)
    ZMIN=ZCOR(JR,2)
    ZMAX=ZCOR(JR,3)
  ELSE
    ZMEAN=_ZERO_
    ZMIN=_ZERO_
    ZMAX=_ZERO_
  ENDIF
  ZDEC=REAL(JR,JPRB)/REAL(JPDIST,JPRB)*RA*RPI
  WRITE(NULOUT,308) ZDEC,ZMEAN,ZMIN,ZMAX,ITOTAL(JR)
ENDDO
308 FORMAT(1X,F11.1,3(1X,F11.7),1X,I11)

WRITE(NULOUT,*) 'SUBROUTINE CORGLOB COMPLETED.'
RETURN
END SUBROUTINE CORGLOB
