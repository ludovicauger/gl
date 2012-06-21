!     ------------------------------------------------------------------

!     EFFICENT WAVE NUMBER FOR EACH WAVE NUMBER COUPLE (N,M)


      FKSTAR(KN,KM,KNSMAX,KNMSMAX)=INT(KNSMAX*SQRT((REAL(KN)
     &                             /REAL(KNSMAX))**2 + (REAL(KM)
     &                             /REAL(KNMSMAX))**2) + 0.49)
!     ------------------------------------------------------------------


