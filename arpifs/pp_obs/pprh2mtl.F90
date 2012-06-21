SUBROUTINE PPRH2MTL(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,PRHMAX,PRHMIN,&
                  &PAPF5,PQ5,PT5,&
                  &PAPF,PQ,PT,&
                  &PRH25,PES5,&
                  &PRH2)

!**** *PPRH2MTL* - TANGENT LINEAR OF RELATIVE HUMIDITY AT 2 METERS

!     PURPOSE
!     -------

!**   INTERFACE
!     ---------
!       *CALL* *PRH2MTL(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               ZPRESF5(1,NFLEVG),ZQF5(1,NFLEVG),ZTF5(1,NFLEVG),
!     I               ZPRESF(1,NFLEVG),ZQF(1,NFLEVG),ZTF(1,NFLEVG),
!     I               PRH25,
!     O               PRH2)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PAPF5(KPROMA)             - FULL PRESSURE  ON THE LOWER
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
!        *GPRHTL*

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






#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

!     DUMMY REAL SCALARS
REAL_B :: PRHMAX
REAL_B :: PRHMIN

REAL_B :: PAPF5(KPROMA)
REAL_B :: PAPF(KPROMA)
REAL_B :: PQ5(KPROMA)
REAL_B :: PQ(KPROMA)
REAL_B :: PT5(KPROMA)
REAL_B :: PT(KPROMA)
REAL_B :: PRH25(KPROMA)
REAL_B :: PRH2(KPROMA)
REAL_B :: PES5(KPROMA)
REAL_B :: ZES(KPROMA)
REAL_B :: PINTH(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZEPHUM


!*    1.   CONSTANT DEFINITIONS
!          --------------------

!     1.1    ZEPHUM IS A MINIMUM THRESHOLD FOR THE
!            RELATIVE HUMIDITY IN THE SURFACE LAYER
!            (TO PREVENT UNREALISTIC DEW POINT TEMPERATURE)

ZEPHUM=5.E-2_JPRB


!*    1.2  COMPUTE THE TANGENT LINEAR OF
!          RELATIVE HUMIDITY LOWER MODEL LAYER

CALL GPRHTL(.TRUE.,KPROMA,KIDIA,KFDIA, 1 ,PRHMAX,PRHMIN,&
          &PQ,PT,PAPF,&
          &ZES,PRH2,&
          &PES5,PAPF5,PQ5,PT5)


!*    1.3       COMPUTE THE TANGENT LINEAR OF RELATIVE HUMIDITY
!               AT THE SURFACE

DO JL=KIDIA,KFDIA
  IF(PRH25(JL) <= ZEPHUM) THEN
    PRH2(JL)=_ZERO_
  ENDIF
ENDDO

!     ----------------------------------------------------

RETURN
END SUBROUTINE PPRH2MTL
