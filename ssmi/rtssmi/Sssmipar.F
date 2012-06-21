      SUBROUTINE SSSMIPAR ( KANAL, PPAR )
C
C       TO SET SSMI CHANNEL DATA
C
C     KANAL = CHANNEL NUMBER (1,...,4)
C     COMMON/SFREQ/FCENT,SIDE1,SIDE2,HBAND,SURFE
C        FCENT = CENTRAL FREQUENCY (GHZ)
C        SIDE1 =  FIRST SIDEBAND OR LOCAL OSCILLATOR FREQUENCY (GHZ)
C        SIDE2 = SECOND SIDEBAND OR LOCAL OSCILLATOR FREQUENCY (GHZ)
C        HBAND = HALF-BANDWIDTH (MHZ)
C        SURFE = 1. IF THERE IS SURFACE INFLUENCE, 0. IF NONE
C        NPOL  = POLARIZATION 1:Vertical, 2:horizontal
C
      USE YOMCHAN
      REAL PPAR(6)
C      
      REAL ZPAR1(6,7),ZPAR2(6,9)
C
C SSM/I     
      DATA ZPAR1/ 19.35 , 0., 0.,  250., 1., 1., 
     .            19.35 , 0., 0.,  250., 1., 2., 
     .            22.235, 0., 0.,  250., 1., 1., 
     .            37.00 , 0., 0.,  250., 1., 1., 
     .            37.00 , 0., 0.,  250., 1., 2., 
     .            85.50 , 0., 0., 1000., 1., 1.,
     .            85.50 , 0., 0., 1000., 1., 2./
C TMI
      DATA ZPAR2/ 10.65 , 0., 0.,   50., 1., 1.,
     .            10.65 , 0., 0.,   50., 1., 2.,
     .            19.35 , 0., 0.,  250., 1., 1.,
     .            19.35 , 0., 0.,  250., 1., 2.,
     .            21.3  , 0., 0.,  100., 1., 1.,
     .            37.00 , 0., 0., 1000., 1., 1.,
     .            37.00 , 0., 0., 1000., 1., 2.,
     .            85.50 , 0., 0., 1500., 1., 1.,
     .            85.50 , 0., 0., 1500., 1., 2./
C      
      J=KANAL
      DO 100 I=1,6
        IF (NCHAN.EQ.7) THEN
          PPAR(I)=ZPAR1(I,J)
        ELSE IF (NCHAN.EQ.9) THEN
          PPAR(I)=ZPAR2(I,J)
        ELSE
          WRITE(6,*)'***SSMIPAR : PPAR UNDEFINED FOR NCHAN= ',NCHAN
          STOP
        ENDIF
 100  CONTINUE
      RETURN
      END
