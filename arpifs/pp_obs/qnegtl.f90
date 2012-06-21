      SUBROUTINE QNEGTL(KPROMA,KIDIA,KFDIA,KFLEV,
     &                  PQ5,PQ,PQN)

!**** *QNEGTL* - TANGENT LINEAR OF QNEG

!     PURPOSE
!     -------
!          TAKES AWAY ALL THE NEGATIVE VALUES
!          OF THE SPECIFIC HUMIDITY MODEL VARIABLE


!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                  (INPUT-C)
!        KIDIA             - INDEX OF START POINT                   (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                   (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS        (INPUT-C)
!        PQ (KPROMA)       - SPECIFIC HUMIDITY ON THE LOWER
!                            LEVEL.                         Kg/Kg   (INPUT)
!        PQN(KPROMA)       - POSITIVE SPECIFIC HUMIDITY
!                            ON THE LOWER LEVEL.            Kg/Kg   (OUTPUT)

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!        ORIGINAL : 92-05-27
!     ------------------------------------------------------------------

      REAL PQ5(KPROMA)
      REAL PQ(KPROMA)
      REAL PQN(KPROMA)
      DO JL=KIDIA,KFDIA
        IF(PQ5(JL).GT.0.) THEN
          PQN(JL)=PQ(JL)
        ELSE
          PQN(JL)=0.
        ENDIF
      ENDDO

! ---------------------------------------------------------

      RETURN
      END SUBROUTINE QNEGTL



