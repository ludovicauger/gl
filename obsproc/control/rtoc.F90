SUBROUTINE rtoc(preal_v, cdhar_v, kl)

!**** SUBROUTINE rtoc - To convert from 64-bit REAL to CHAR

!        S.Saarinen     ECMWF     27/6/95                                  

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL rtoc(preal_v, cdhar_v, kl)
!     WHERE:
!           preal_v = 64-bit REAL-vector (INPUT) of n elements
!                     each holding one ASCII-value [0..255]
!                     of a character
!           cdhar_v = A character-string (OUTPUT) where the result of 
!                     each ASCII to CHAR()-conversion goes
!           kl      = length of the REAL-vector and character-string


!-----------------------------------------------------------------------        


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM) :: kl
!-- The following MUST be 64-bit REALs [i.e. REAL(8) on Fortran-90]
REAL(KIND=JPRB) ::    preal_v(kl)
character(len=*) cdhar_v

INTEGER(KIND=JPIM) :: j
do j=1,kl
  cdhar_v(j:j) = char(int(preal_v(j)))
enddo
END SUBROUTINE rtoc



