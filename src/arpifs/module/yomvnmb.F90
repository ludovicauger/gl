MODULE YOMVNMB

USE PARKIND1, ONLY : JPIM
USE PARCMA,   ONLY : JPMXVAR

IMPLICIT NONE

SAVE

!*     YOMVNMB - CMA VARIABLE NUMBERING

!        D. VASILJEVIC   ECMWF     15/09/94

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NOVARIB       I     NO. OF VARIABLES
!     NVNUMB()      I     Variable numbers as described in odb/ddl/varno.h and ifs/setup/suvnmb.F90       


INTEGER(KIND=JPIM) :: NOVARIB
INTEGER(KIND=JPIM) :: NVNUMB(JPMXVAR)

!-----------------------------------------------------------------------

END MODULE YOMVNMB
