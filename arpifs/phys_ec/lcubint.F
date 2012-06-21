      SUBROUTINE LCUBINT(KPROMA,KMAX,KLONS,KF,KRINT,KRFO,K0,
     & PIN,POUT)

!**** *LCUBINT * - PERFORM LAGRANGIAN CUBIC INTERPOLATION


!     Purpose.
!     --------
!           LCUBINT PERFORMS A CUBIC INTERPOLATION ON A NUMBER OF
!           COURSE GRID VECTORS TO PRODUCE THE SAME NUMBER OF FINE
!           GRID VECTORS.
!           THIS ROUTINE IS CALLED BY RADINT WHEN NAMELIST VARIABLE
!           NRADC2F IS 2 AND NRINT IS .GT. 1, FOR EACH LATITUDE ROW.

!**   Interface.
!     ----------
!        *call* *lcubint(...

!        Explicit arguments :
!        --------------------
! KPROMA : LEADING DIMENSION OF OUTPUT VECTORS (FINE   GRID)
! KMAX   : LEADING DIMENSION OF INPUT  VECTORS (COURSE GRID)
! KF     : NUMBER OF VECTORS (TO BE INTERPOLATED)
! KLONS  : LENGTH OF OUTPUT VECTORS (FINE   GRID)
! KRINT  : INTERVAL BETWEEN FINE GRID POINTS
! KRFO   : OFFSET TO FIRST COURSE POINT IN FINE GRID
! K0     : INDEX ARRAY FOR INPUT VECTORS (COURSE GRID), SET UP
!        : TO RESOLVE LATITUDE BOUNDARY POINTS
! PIN    : COURSE GRID VECTORS
! POUT   : FINE GRID VECTORS

!        Implicit arguments :    NONE
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        NONE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        George Mozdzynski 94-12-22

!     Modifications.
!     --------------

!     ------------------------------------------------------------------


      USE PARRINT  , ONLY : JPRADCW  ,JPRADCE

      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PIN(KMAX,KF)
      INTEGER K0(-JPRADCW:JPRADCE,0:KMAX)
!     OUTPUT:
      REAL POUT(KPROMA,KF)
!     FUNCTIONS:
      FCLO1(PD)=-PD*(PD-1.0)*(PD-2.0)/6.0
      FCLO2(PD)= 0.50*(PD+1.0)*(PD-2.0)*(PD-1.0)
      FCLO3(PD)=-0.50*(PD+1.0)*(PD-2.0)* PD
      FCLO4(PD)=PD*(PD-1.0)*(PD+1.0)/6.0

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


      IF( KRINT.EQ.2 )THEN

        IF( KRFO.LT.0 .OR. KRFO.GT.1 )THEN
          CALL ABOR1(' LCUBINT : INVALID OFFSET - INTERNAL ERROR 2')
        ENDIF
        IST1=MOD(KRFO+0,2)+1
        IST2=MOD(KRFO+1,2)+1
        IRFO=MOD(KRFO+1,2)+1
        DO JK=1,KF
          DO JL=IST1,KLONS,2
            JLC=(JL-IRFO+1)/2+1
            POUT(JL,JK) = PIN(K0( 0,JLC),JK)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST2,KLONS,2
            JLC=(JL-IRFO+1)/2+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(0.50)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(0.50)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(0.50)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(0.50)
          ENDDO
        ENDDO

      ELSEIF( KRINT.EQ.3 )THEN

        IF( KRFO.LT.0 .OR. KRFO.GT.2 )THEN
          CALL ABOR1(' LCUBINT : INVALID OFFSET - INTERNAL ERROR 3')
        ENDIF
        IST1=MOD(KRFO+0,3)+1
        IST2=MOD(KRFO+1,3)+1
        IST3=MOD(KRFO+2,3)+1
        IRFO=MOD(KRFO+2,3)+1
        DO JK=1,KF
          DO JL=IST1,KLONS,3
            JLC=(JL-IRFO+2)/3+1
            POUT(JL,JK) = PIN(K0( 0,JLC),JK)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST2,KLONS,3
            JLC=(JL-IRFO+2)/3+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(1.0/3.0)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(1.0/3.0)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(1.0/3.0)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(1.0/3.0)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST3,KLONS,3
            JLC=(JL-IRFO+2)/3+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(2.0/3.0)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(2.0/3.0)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(2.0/3.0)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(2.0/3.0)
          ENDDO
        ENDDO

      ELSEIF( KRINT.EQ.4 )THEN

        IF( KRFO.LT.0 .OR. KRFO.GT.3 )THEN
          CALL ABOR1(' LCUBINT : INVALID OFFSET - INTERNAL ERROR 4')
        ENDIF
        IST1=MOD(KRFO+0,4)+1
        IST2=MOD(KRFO+1,4)+1
        IST3=MOD(KRFO+2,4)+1
        IST4=MOD(KRFO+3,4)+1
        IRFO=MOD(KRFO+3,4)+1
        DO JK=1,KF
          DO JL=IST1,KLONS,4
            JLC=(JL-IRFO+3)/4+1
            POUT(JL,JK) = PIN(K0( 0,JLC),JK)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST2,KLONS,4
            JLC=(JL-IRFO+3)/4+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(0.25)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(0.25)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(0.25)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(0.25)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST3,KLONS,4
            JLC=(JL-IRFO+3)/4+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(0.50)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(0.50)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(0.50)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(0.50)
          ENDDO
        ENDDO
        DO JK=1,KF
          DO JL=IST4,KLONS,4
            JLC=(JL-IRFO+3)/4+1
            POUT(JL,JK) = PIN(K0(-1,JLC),JK)*FCLO1(0.75)+
     &       PIN(K0( 0,JLC),JK)*FCLO2(0.75)+
     &       PIN(K0( 1,JLC),JK)*FCLO3(0.75)+
     &       PIN(K0( 2,JLC),JK)*FCLO4(0.75)
          ENDDO
        ENDDO

      ELSE

        CALL ABOR1(' LCUBINT : INVALID INTERPOLATION VALUE')

      ENDIF

      RETURN
      END SUBROUTINE LCUBINT
