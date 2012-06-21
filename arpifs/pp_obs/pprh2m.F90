SUBROUTINE PPRH2M(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,PRHMAX,PRHMIN,&
                  &PAPF,PQ,PT,&
                  &PES,&
                  &PRH2)

!**** *PPRH2M* - POST-PROCESS RELATIVE HUMIDITY AT 2 METERS

!     PURPOSE
!     -------
!          COMPUTE AND PERFORMS THE VERTICAL INTERPOLATION OF
!          2 METRES RELATIVE HUMIDITY GIVEN THE LOWER AND THE
!          SURFACE MODEL CO-ORDINATE LEVELS.

!**   INTERFACE
!     ---------
!       *CALL* *PRH2M(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               ZPRESF5(1,NFLEVG),ZQF5(1,NFLEVG),ZTF5(1,NFLEVG),
!     O               PRH2)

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

!        PRH2(KPROMA)              - POST-PROCESSED 2 M RELATIVE
!                                    HUMIDITY                          (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        *GPRH*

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

REAL_B :: PAPF(KPROMA)
REAL_B :: PQ(KPROMA)
REAL_B :: PT(KPROMA)
REAL_B :: PRH2(KPROMA)
REAL_B :: PES(KPROMA)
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


!*    1.2       COMPUTE RELATIVE HUMIDITY LOWER MODEL LAYER

CALL GPRH(.TRUE.,KPROMA,KIDIA,KFDIA, 1 ,PRHMAX,PRHMIN,PQ,PT,PAPF,PES,PRH2 )

!*    1.3       COMPUTE RELATIVE HUMIDITY IN SURFACE LAYER

DO JL=KIDIA,KFDIA
  PRH2(JL)=MAX(ZEPHUM,PRH2(JL))
ENDDO

!     ----------------------------------------------------

RETURN
END SUBROUTINE PPRH2M
