      FUNCTION GEE(KL,KN)


      USE YOMOPF   , ONLY : AD       ,AX       ,AY       ,GRID     ,R2PI

#ifdef DOC

!**** *GEE* -  Used by Remez exchange algorithm

!  Explicit arguments :  KL (Input) :  reference/current index
!  -------------------   KN (Input) :  number of points

!  Implicit arguments :  GRID , AD , AX , AY (Input)
!  -------------------   ( common YOMOPF )

!  Modifications :
!  -------------
!      G. Radnoti : 93-01-20  copy and adaptation
!      D. Giard   : 95-04-07  splitting,doctor form,single precision

!----------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      REAL GEE

      ZX = COS(R2PI*GRID(KL))
      ZN = 0.
      ZE = 0.
      DO J =1,KN
        ZT = AD(J)/(ZX-AX(J))
        ZN = ZN+ZT
        ZE = ZE+ZT*AY(J)
      ENDDO
      GEE = ZE/ZN

      RETURN
      END
