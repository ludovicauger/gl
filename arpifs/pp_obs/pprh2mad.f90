      SUBROUTINE PPRH2MAD(
     &                  KPROMA,KIDIA,KFDIA,KFLEV,PRHMAX,PRHMIN,
     &                  PAPF5,PQ5,PT5,
     &                  PAPF,PQ,PT,
     &                  PRH25,PES5,
     &                  PRH2)

!**** *PPRH2MAD* - ADJOINT OF THE TANGENT LINEAR
!                  OF RELATIVE HUMIDITY AT 2 METERS

!     PURPOSE
!     -------

!**   INTERFACE
!     ---------
!       *CALL* *PRH2MAD(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               ZPRESF5(1,NFLEVG),ZQF5(1,NFLEVG),ZTF5(1,NFLEVG),
!     O               ZPRESF(1,NFLEVG),ZQF(1,NFLEVG),ZTF(1,NFLEVG),
!     I               PRH2)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PAPF(KPROMA)              - FULL PRESSURE  ON THE LOWER
!                                    LEVEL                             (INPUT)
!        PQ(KPROMA)                - SPECIFIC HUMIDITY ON THE LOWER
!                                    LEVEL.                            (INPUT)
!        PT(KPROMA)                - TEMPERATURE ON THE LOWER LEVEL    (INPUT)

!        PRH2(KPROMA)              - PERTUTBATION OF 2 M RELATIVE
!                                    HUMIDITY                          (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        *GPRHAD*


!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 92-05-22
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------





      REAL PAPF5(KPROMA)
      REAL PAPF(KPROMA)
      REAL PQ5(KPROMA)
      REAL PQ(KPROMA)
      REAL PT5(KPROMA)
      REAL PT(KPROMA)
      REAL PRH25(KPROMA)
      REAL PRH2(KPROMA)
      REAL PES5(KPROMA)
      REAL ZES(KPROMA)

!*    1.   CONSTANT DEFINITIONS
!          --------------------

!     1.1    ZEPHUM IS A MINIMUM THRESHOLD FOR THE
!            RELATIVE HUMIDITY IN THE SURFACE LAYER
!            (TO PREVENT UNREALISTIC DEW POINT TEMPERATURE)

      ZEPHUM=5.E-2


!*    1.2   COMPUTE THE ADJOINT OF THE TANGENT LINEAR OF RELATIVE HUMIDITY


      DO JL=KIDIA,KFDIA
        IF(PRH25(JL).GT.ZEPHUM) THEN
          PRH2(JL)=PRH2(JL)
        ELSE
          PRH2(JL)=0.
        ENDIF
        ZES(JL)=0.
      ENDDO

      CALL GPRHAD(
     &          KPROMA,KIDIA,KFDIA, 1 ,PRHMAX,PRHMIN,
     &          PQ,PT,PAPF,
     &          ZES,PRH2,
     &          PES5,PAPF5,PQ5,PT5)

!     ----------------------------------------------------

      RETURN
      END SUBROUTINE PPRH2MAD
