      SUBROUTINE MVECTR(KN,KLEV,PU,PB0,PALP,PD)

!   Purpose: 
!   -------
!      Solution of  2x2 block tridiagonal matrix equation


!   Author:
!   -------
!     M. Tolstykh, 04/1996

!  INPUT:
      REAL PD(KLEV,KN),PB0(KLEV,4)
      REAL PALP(9,KN)
!  OUTPUT:
      REAL PU(2,KLEV,KN)
!  LOCAL:
      REAL ZBT(2,KLEV,KN)    

      DO JK = 1, KLEV
        ZDET = 1.0/(PB0(JK,1)*PB0(JK,4)-PB0(JK,2)*PB0(JK,3))
        ZBT(1,JK,1) = PB0(JK,4)*PD(JK,1) * ZDET 
        ZBT(2,JK,1) = -PB0(JK,3)*PD(JK,1) * ZDET       
      ENDDO

      DO JJ = 2, KN-1
        DO JK = 1, KLEV
          ZV1 = -PALP(5,JJ)*ZBT(1,JK,JJ-1) + PD(JK,JJ)
          ZV2 = -PALP(5,JJ)*ZBT(2,JK,JJ-1) 
          ZBT(1,JK,JJ) = PALP(9,JJ)*ZV1 - PALP(7,JJ)*ZV2 
          ZBT(2,JK,JJ) = -PALP(8,JJ)*ZV1 + PALP(6,JJ)*ZV2     
        ENDDO
      ENDDO

      DO JK = 1, KLEV
        ZV1 = -PALP(5,KN)*ZBT(1,JK,KN-1) + PD(JK,KN) 
        ZV2 = -PALP(5,KN)*ZBT(2,JK,KN-1) 
        PU(1,JK,KN) = PALP(9,KN)*ZV1 - PALP(7,KN)*ZV2 
        PU(2,JK,KN) = -PALP(8,KN)*ZV1 + PALP(6,KN)*ZV2
      ENDDO

      DO JJ = KN-1, 1, -1
        DO JK = 1, KLEV
          PU(1,JK,JJ) = PALP(1,JJ)*PU(1,JK,JJ+1)
     &                  + PALP(2,JJ)*PU(2,JK,JJ+1) + ZBT(1,JK,JJ)
          PU(2,JK,JJ) = PALP(3,JJ)*PU(1,JK,JJ+1)
     &                  + PALP(4,JJ)*PU(2,JK,JJ+1) + ZBT(2,JK,JJ)
        ENDDO
      ENDDO

! ----------------------------------------------------------

      RETURN
      END SUBROUTINE MVECTR


