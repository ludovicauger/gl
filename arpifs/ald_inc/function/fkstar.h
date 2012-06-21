!     ------------------------------------------------------------------

!     EFFICENT WAVE NUMBER FOR EACH WAVE NUMBER COUPLE (N,M)

REAL_B :: FKSTAR
INTEGER_M :: KN, KM, KNSMAX, KNMSMAX
INTEGER_M, PARAMETER :: JPKFKSTAR = KIND(FKSTAR)

FKSTAR(KN,KM,KNSMAX,KNMSMAX)=INT(KNSMAX*SQRT((REAL(KN,JPKFKSTAR)&
                               &/REAL(KNSMAX,JPKFKSTAR))**2 &
                               &+(REAL(KM,JPKFKSTAR)&
                               &/REAL(KNMSMAX,JPKFKSTAR))**2)&
                               &+ 0.49_JPRB)
!     ------------------------------------------------------------------



