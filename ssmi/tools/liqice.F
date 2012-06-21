C.......................................................................
C
       SUBROUTINE LIQICE ( N, T, FLIQ )
C
C.......................................................................
C
C Compute the fraction of liquid of the (liquid+ice) content
C
C Derived from the IFS function 'fcctre' of the physic.
C
C L. Phalippou 12/08/94
C.......................................................................
C
C Inputs:
C N: number of levels
C T(): Temperature (K)
C Output:
C F(): fraction (0-1)
C
C The constant TICE and TWAT are those used in IFS.
C.......................................................................
C
       IMPLICIT NONE
       INTEGER N,I
       REAL T(N), FLIQ(N)
       REAL TWAT, TICE
C       
C.......................................................................
C
       TWAT=273.
       TICE=253.
C       
       DO I=1,N
       FLIQ(I)=MIN(1.,((MAX(TICE,MIN(TWAT,T(I)))-TICE)/(TWAT-TICE))**2)
       ENDDO
C
       RETURN
       END       
