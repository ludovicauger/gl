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

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA

      IMPLICIT LOGICAL(L)
      PARAMETER(JPDIST=1000)
      REAL PDG(NDLON,NDGL,NDLON,NDGL)
      REAL ZCOR(0:JPDIST,5)
      INTEGER ITOTAL(0:JPDIST)
!     ---------------------------------------------------------------
!*       1. Min,mean,rms,max,stddev of matrix
!           ---------------------------------

      WRITE(NULOUT,*) 'GLOBAL STATISTICS ON CORRELATIONS:'
      ZMIN=1.E99
      ZSUM=0.
      ZSUM2=0.
      ZMAX=-1.E99
      DO J1=1,NDLON
        DO J2=1,NDGL
          DO J3=1,NDLON
            DO J4=1,NDGL
              ZB=PDG(J1,J2,J3,J4)
              IF (ZB.LT.ZMIN) ZMIN=ZB
              ZSUM=ZSUM+ZB
              ZSUM2=ZSUM2+ZB*ZB
              IF (ZB.GT.ZMAX) ZMAX=ZB
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      ITOT=NDGL*NDLON*NDGL*NDLON
      ZMEAN=ZSUM/REAL(ITOT)
      ZRMS=SQRT(ZSUM2/REAL(ITOT))
      ZECT=SQRT(ZSUM2/REAL(ITOT)-ZMEAN*ZMEAN)
      WRITE(NULOUT,*)
     &  'MIN        MEAN        RMS         MAX          STD DEV'
106   FORMAT(5(2X,G10.3))
      WRITE (NULOUT,106) ZMIN,ZMEAN,ZRMS,ZMAX,ZECT
!     max absolute value for below
      ZZTOP=ABS(ZMAX)
      IF (ABS(ZMIN).GT.ZZTOP) ZZTOP=ABS(ZMIN)

!*      2. Histogram
!          ---------

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' HISTOGRAM OF SIGNED COEFFICIENTS :'
      WRITE(NULOUT,*) ' START        STOP            POPULATION'
      DO JCLAS=-20,19
!     definition of regular classes spanning (-1,1)
        ZMINO=REAL(JCLAS)/20.
        ZMAJO=ZMINO+1./20.
        IF (JCLAS.EQ.19) ZMAJO=ZMAJO*1.00001
!     class definition ok.: now let's fill class (zmino,zmajo)
        JNOMB=0
        DO J1=1,NDLON
          DO J2=1,NDGL
            DO J3=1,NDLON
              DO J4=1,NDGL
                ZB=PDG(J1,J2,J3,J4)
                IF ((ZB.GE.ZMINO).AND.(ZB.LT.ZMAJO)) JNOMB=JNOMB+1
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        WRITE(NULOUT,201) ZMINO,ZMAJO,JNOMB
201     FORMAT(1X,F12.3,2X,F12.3,2X,I9)
      ENDDO

!*      3. Composit of coefficients against distance r
!          -------------------------------------------

!     In fact it is an histogram with even diameter=distance step
      WRITE(NULOUT,*) 'COMPOSIT OF CORREL AGAINST RADIUS'
      DO JR=0,JPDIST
        ZCOR(JR,1)=0.
        ZCOR(JR,2)=1.E99
        ZCOR(JR,3)=-1.E99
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
              IR=INT(ZDIS/(RA*RPI)*JPDIST+.5)
              IF ((IR.LT.0).OR.(IR.GT.JPDIST)) THEN
                WRITE(NULOUT,*)'**ERROR IN DISTANCE CALCULATION:DIST=',
     &           ZDIS
                CALL ABOR1('ERROR IN CORDIA, LOOP 306')
              ENDIF
              ZB=PDG(J1,J2,J3,J4)
              ZCOR(IR,1)=ZCOR(IR,1)+ZB
              IF (ZB.LT.ZCOR(IR,2)) ZCOR(IR,2)=ZB
              IF (ZB.GT.ZCOR(IR,3)) ZCOR(IR,3)=ZB
              ITOTAL(IR)=ITOTAL(IR)+1
            ENDDO
          ENDDO
        ENDDO
      ENDDO
!        Now, print it sorted with increasing distance
      WRITE(NULOUT,*)
     &  ' DISTANCE      MEAN           MIN           MAX        POP'
      DO JR=0,JPDIST
        IF (ITOTAL(JR).GT.0) THEN
          ZMEAN=ZCOR(JR,1)/ITOTAL(JR)
          ZMIN=ZCOR(JR,2)
          ZMAX=ZCOR(JR,3)
        ELSE
          ZMEAN=0.
          ZMIN=0.
          ZMAX=0.
        ENDIF
        ZDEC=REAL(JR)/REAL(JPDIST)*RA*RPI
        WRITE(NULOUT,308) ZDEC,ZMEAN,ZMIN,ZMAX,ITOTAL(JR)
      ENDDO
308   FORMAT(1X,F11.1,3(1X,F11.7),1X,I11)

      WRITE(NULOUT,*) 'SUBROUTINE CORGLOB COMPLETED.'
      RETURN
      END SUBROUTINE CORGLOB
