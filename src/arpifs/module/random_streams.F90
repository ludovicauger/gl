MODULE RANDOM_STREAMS

!**** *RANDOM_STREAMS*  - Globally-available random number streams 

!     Modifications.
!     --------------
!        Original : 2004-05-06 - Mike Fisher

USE RANDOM_NUMBERS, ONLY : randomNumberStream

IMPLICIT NONE

SAVE

TYPE (randomNumberStream) :: yd_random_stream_scan2mtl
TYPE (randomNumberStream) :: yd_random_stream_stochphys

END MODULE RANDOM_STREAMS
