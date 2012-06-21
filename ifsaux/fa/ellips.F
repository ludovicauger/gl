      SUBROUTINE ELLIPS(KSMAX,KMSMAX,KNTMP,KMTMP)
C
C ***ELLIPS*** - General routine for computing elliptic truncation
C
C    Purpose.
C    --------
C       Computation of zonal and meridional limit wavenumbers within the ellipse
C    Interface:
C    ----------
C                   *CALL* *ELLIPS *
C
C        Explicit arguments :
C        --------------------
C
C        Implicit arguments :
C        --------------------
C
C
C     Method.
C     -------
C        See documentation
C
C     Externals.   NONE.
C     ----------
C
C     Reference.
C     ----------
C        ARPEGE/ALADIN documentation
C
C     Author.
C     -------
C        G. Radnoti LACE 97/04/04
C
C     Modifications.
C-------------------------------------------------------------
C
      INTEGER KSMAX, KMSMAX
      INTEGER KNTMP(0:KMSMAX),KMTMP(0:KSMAX)
C
      INTEGER JM, JN
C
      REAL ZEPS, ZKN, ZKM
C
       ZEPS=1.E-10
C
C 1. Computing meridional limit wavenumbers along zonal wavenumbers
C
 100  CONTINUE
      DO 110 JM=1,KMSMAX-1
      ZKN = REAL(KSMAX)/REAL(KMSMAX)*
     1 SQRT(AMAX1(0.,REAL(KMSMAX**2-JM**2)))
        KNTMP(JM)=INT(ZKN+ZEPS)
 110  CONTINUE
      KNTMP(0)=KSMAX
      KNTMP(KMSMAX)=0 
C
C 2. Computing zonal limit wavenumbers along meridional wavenumbers
C             
 200  CONTINUE
      DO 210 JN=1,KSMAX-1
       ZKM = REAL(KMSMAX)/REAL(KSMAX)*
     1 SQRT(AMAX1(0.,REAL(KSMAX**2-JN**2)))
        KMTMP(JN)=INT(ZKM+ZEPS)
 210  CONTINUE
      KMTMP(0)=KMSMAX
      KMTMP(KSMAX)=0                     
C
      RETURN
      END      
            


