#ifndef SCALAR
!OCL  NOUNROLL,NOPREEX,NOEVAL
      SUBROUTINE SGEMMX(NRP,NCP,M,
     &                  ONE,SA,IAC,IAR,SB,IBC,IBR,
     &                  ZER,SC,ICC,ICR)
C
C  Fortran subroutine equivalent to SGEMMX using SSLII dvmggm routine
C
C   C=A*B  , with arbitrary increments IAC,IAR, IBC,IBR, ICC,ICR
C
C  It will only work if ONE=1.0 and ZER=0.0
C
      REAL SA(*),SB(*),SC(*)
      REAL A(NRP,m),B(m,NCP),C(NRP,NCP)
C
C   Check if ONE and ZERO have valid values, else ABORT
C
      IF (ONE.NE.1.0D0.OR.ZER.NE.0.0D0)
     &     CALL ABOR1(' UNVALID ARGUMENTS IN SGEMMX CALL')
c
      if(ncp.eq.0) return
c
      do 1000 j=1,m
!OCL  NOVREC
      do 1000 i=1,nrp
        a(i,j)=SA(1+(I-1)*IAC+(J-1)*IAR)
1000  continue
c
      do 1100 k=1,ncp
!OCL  NOVREC
      do 1100 j=1,m
        b(j,k)=SB(1+(J-1)*IBC+(K-1)*IBR)
1100  continue
  
#ifndef BLAS
      call dvmggm(a,nrp,b,m,c,nrp,nrp,m,ncp,icon)
      if(icon.ne.0) stop 'icon error at dvmggm SGEMMX.f'
#endif
#ifdef BLAS
      CALL DGEMM('N','N',NRP,NCP,M,ONE,A,NRP,B,M,ZER,C,NRP)
#endif

      do 1200 k=1,ncp
!OCL  NOVREC
      do 1200 i=1,nrp
        SC(1+(I-1)*ICC+(K-1)*ICR)=c(i,k)
1200  continue
      RETURN
      END
#endif
#ifdef SCALAR
      SUBROUTINE SGEMMX(NRP,NCP,M,
     &                  ONE,SA,IAC,IAR,SB,IBC,IBR,
     &                  ZER,SC,ICC,ICR)
C
C  Fortran subroutine equivalent to SGEMMX, made from CRAY MXMA(3SCI)
C  See page 170 in CRAY Res. SR-2081 5.0
C
C   C=A*B  , with arbitrary increments IAC,IAR, IBC,IBR, ICC,ICR
C
C  It will only work if ONE=1.0 and ZER=0.0
C
      IMPLICIT LOGICAL (L)
      REAL SA(*),SB(*),SC(*)
C
C   Check if ONE and ZERO have valid values, else ABORT
C
      IF((ONE.NE.1.0.OR.ZER.NE.0.0).and.(ONE.NE.1.0D0.OR.ZER.NE.0.0D0))
     &     CALL ABOR1(' UNVALID ARGUMENTS IN SGEMMX CALL')
C  Initialize product
      DO 120 K=1,NCP
       DO 110 I=1,NRP
        SC(1+(I-1)*ICC+(K-1)*ICR) = 0.
C       (C(I,K) := 0.)
110    CONTINUE
120   CONTINUE
C  Multiply matrices from SA and SB
      DO 230 K=1,NCP
       DO 220 J=1,M
        DO 210 I=1,NRP
         SC(1+(I-1)*ICC+(K-1)*ICR)
     &     =SC(1+(I-1)*ICC+(K-1)*ICR)
     &      +SA(1+(I-1)*IAC+(J-1)*IAR)
     &       *SB(1+(J-1)*IBC+(K-1)*IBR)
C        (C(I,K):=C(I,K)+A(I,J)*B(J,K))
210     CONTINUE
220    CONTINUE
230   CONTINUE
      RETURN
      END
#endif
