MODULE YOMRANDOM_STREAMS

!**** *YOMRANDOM_STREAMS*  - Globally-available random number streams 

!  Original :      2004-05-06 - Mike Fisher
!  Modifications: 07-09-2006 - Judith Berner
!                              added random number streams for stochastic physics
   
                  

USE RANDOM_NUMBERS_MIX, ONLY: randomNumberStream

IMPLICIT NONE

SAVE

TYPE :: TRANDOM_STREAMS
TYPE (randomNumberStream) :: scan2mtl
TYPE (randomNumberStream) :: stochphys
TYPE (randomNumberStream) :: stochphys_CABS
TYPE (randomNumberStream) :: stochphys_SPBS
TYPE (randomNumberStream) :: stochphys_RVP
TYPE (randomNumberStream) :: stoph_SPBS_T
TYPE (randomNumberStream) :: stoph_RVP_T
END TYPE TRANDOM_STREAMS

TYPE(TRANDOM_STREAMS), POINTER :: YR_RANDOM_STREAMS => NULL()

END MODULE YOMRANDOM_STREAMS
