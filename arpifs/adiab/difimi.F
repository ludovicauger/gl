      SUBROUTINE DIFIMI(KLTST,KLATMX,KLATP,KLEV,PVER,PSCD,PAL,PDV)

!  Implicit fourth-order horizontal diffusion for wavenumber KM#0

!     Explicit arguments :
!     --------------------
!      Input  
!      -----
!        KLTST - starting latitude of computations
!        KLATMX - first dimension of array
!        KLATP - length of computations in latitude
!        KLEV - vertical dimension
!        PVER - vertical dependency of Kd * ratio of Kd/Kd_min for given field
!        PSCD - scaling factor
!        PAL  - precomputed array for matrix inversion

!      Input/output  
!      ------------
!        PDV - array to be processed


!   Author:
!   -------
!     M. Tolstykh, 04/1996

!   INPUT:
      REAL PAL(9,0:KLATP)
      REAL PSCD(0:KLATP)
      REAL PVER(KLEV)
!   INPUT/OUTPUT:
      REAL PDV(0:KLATMX,2,KLEV)
!   LOCAL:
      REAL ZD1(KLEV,0:KLATP),ZD2(KLEV,0:KLATP)
      REAL ZB(KLEV,4)
      REAL ZTT(2,KLEV,0:KLATP,2) 

      DO JK = 1, KLEV
        DO JJ = 0, KLATP
          ZD1(JK,JJ) = PDV(JJ+KLTST,1,JK) * PSCD(JJ)/PVER(JK) 
          ZD2(JK,JJ) = PDV(JJ+KLTST,2,JK) * PSCD(JJ)/PVER(JK) 
        ENDDO
        ZB(JK,1) = 1.0
        ZB(JK,2) = 0.0
        ZB(JK,3) = 0.0
        ZB(JK,4) = 1.0
      ENDDO

      CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,1),ZB,PAL,ZD1)
      CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,2),ZB,PAL,ZD2)

      DO JK = 1, KLEV
        DO JJ = 0, KLATP
          PDV(JJ+KLTST,1,JK) = ZTT(2,JK,JJ,1)*PVER(JK) 
          PDV(JJ+KLTST,2,JK) = ZTT(2,JK,JJ,2)*PVER(JK)
        ENDDO
      ENDDO

! -----------------------------------------------------------

      RETURN
      END SUBROUTINE DIFIMI


