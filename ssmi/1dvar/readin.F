C.................................................................
C
      SUBROUTINE READIN (IUNIT, ILGSET, ICHAN, IPROFSTA, LREC,
     . AREA, LINE, ELE,
     . DATE, TIME0, TIMDEP,
     . LAT, LON,
     . N, P, T, Q, CFR, QL,
     . T2M, Q2M, TSURF, PSURF, WINU, WINV, RLS,
     . ZENSAT,AZIMSAT,
     . TBOBS )
C
       INTEGER IREC,IREC1
       INTEGER ICHAN
       INTEGER IUNIT,ILGSET,IPROFSTA,LREC
       INTEGER AREA(ILGSET),LINE(ILGSET) 
       INTEGER ELE(ILGSET),DATE(ILGSET)
       INTEGER TIME0(ILGSET),TIMDEP(ILGSET)
       REAL LAT(ILGSET),LON(ILGSET)
       REAL P(ILGSET,N+1),T(ILGSET,N+1)
       REAL Q(ILGSET,N+1),CFR(ILGSET,N+1)
       REAL QL(ILGSET,N+1),TBOBS(ILGSET,ICHAN)
       REAL T2M(ILGSET),Q2M(ILGSET)
       REAL TSURF(ILGSET),PSURF(ILGSET)
       REAL WINU(ILGSET),WINV(ILGSET)
       REAL RLS(ILGSET)
       REAL ZENSAT,AZIMSAT
       INTEGER N
C
C      '''''''''''''''''''''''''
       INTEGER NDIM        
       PARAMETER (NDIM=200)
C      The following must be declared real*4 for SGI      
       REAL*4 RIN(NDIM)
C      '''''''''''''''''''''''''       
C Created for compatibility CRAY/SGI (L.Phalippou 13/07/94)
C.................................................................
C            
C Read the atmospheric MODEL profile in *4 bytes
C     Loop on profiles
      IPROFEND=ILGSET+IPROFSTA-1
C     IF (ILGSET.GT.IOBSMAX) THEN
C       PRINT*,'ILGSET>IOBSMAX'
C       STOP
C     ENDIF
C
      DO IREC=IPROFSTA,IPROFEND
      READ (IUNIT,REC=IREC,ERR=7777) (RIN(I),I=1,LREC)
C
C Implicit transformation to required PRECISION 
C which depends on the compiler directive (SGI f77 -r8)
C      
      IREC1=IREC-IPROFSTA+1
      AREA(IREC1)=    NINT(RIN(1))
      LINE(IREC1)=    NINT(RIN(2))
      ELE(IREC1)=     NINT(RIN(3))
      DATE(IREC1)=    NINT(RIN(4))
      TIME0(IREC1)=   NINT(RIN(5))
      TIMDEP(IREC1)=  NINT(RIN(6))
      LAT(IREC1)=          RIN(7)
      LON(IREC1)=          RIN(8)
      N=             NINT(RIN(9))
      
      ISHIFT=9
      DO I=1,N
        P(IREC1,I)=     RIN(I+ISHIFT)
        T(IREC1,I)=     RIN(I+ISHIFT+N)
        Q(IREC1,I)=     RIN(I+ISHIFT+2*N)
        CFR(IREC1,I)=   RIN(I+ISHIFT+3*N)
        QL(IREC1,I)=    RIN(I+ISHIFT+4*N)
      ENDDO
      
      ISHIFT=ISHIFT+5*N
      T2M(IREC1)=         RIN(1+ISHIFT)
      Q2M(IREC1)=         RIN(2+ISHIFT)
      TSURF(IREC1)=       RIN(3+ISHIFT)
      PSURF(IREC1)=       RIN(4+ISHIFT)
      WINU(IREC1)=        RIN(5+ISHIFT)
      WINV(IREC1)=        RIN(6+ISHIFT)
      RLS(IREC1)=         RIN(7+ISHIFT)
      ZENSAT=            RIN(8+ISHIFT)
      AZIMSAT=           RIN(9+ISHIFT)
      
      ISHIFT=9+ISHIFT
      DO I=1,ICHAN
       TBOBS(IREC1,I)=     RIN(I+ISHIFT)
      ENDDO
C     
C     End of loop on profiles
      ENDDO
C
      goto 9999
7777  print*,'error in READ subroutine READIN'      
9999  continue
c
      RETURN
      END
