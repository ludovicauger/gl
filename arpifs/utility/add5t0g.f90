SUBROUTINE ADD5T0G(KFIELDA,KFIELDB,KGL1,KGL2,KSTART,KPROF,PGA,PGB)
!****-------------------------------------------------------------------
!**** *ADD5T0G* - adds 5 array to 0 array in grid-point space.
!****---------------------------------------------------------
!**   Interface.
!     ----------
!        *CALL* *ADD5T0G(...)
!        Explicit arguments :
!        --------------------
!        KFLDA,KFLDB : number of arrays.
!        KGL1,KGL2   : first and last latitude of computations
!        PGA         : input field.
!        PGB         : output field.
!        Implicit arguments :
!        --------------------
!     Method.
!     -------
!     Externals.
!     ----------
!     Reference.
!        J-N. Thepaut  *ECMWF*
!     Modifications.
!     --------------
!      Original   : 94-07-08
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA
USE YOMCT0   , ONLY : LMESSP
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NDIST    ,NDIEND


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELDA
INTEGER_M :: KFIELDB
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KPROF
INTEGER_M :: KSTART


!     ------------------------------------------------------------------
!     arrays.
!     -------
REAL_B :: PGA(NPROMA,KFIELDA), PGB(NPROMA,KFIELDB)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IST, JFLD, JROF


IF (LMESSP) THEN
  IST   = KSTART
  IEND  = KPROF
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
ENDIF

!*    1- CHECK DIMENSION.

IF(KFIELDA /= KFIELDB) THEN
  WRITE(NULOUT,*) ' 5 and 0 ARRAYS HAVE NOT THE SAME DIMENSION'
  CALL ABOR1('ADD5T0G: ABOR1 CALLED')
ENDIF
!     ------------------------------------------------------------------
!*       2.    ADD ARRAYS.


DO JFLD = 1, KFIELDA
  DO JROF = IST,IEND
    PGB(JROF,JFLD) = PGB(JROF,JFLD) + PGA(JROF,JFLD)
  ENDDO
ENDDO
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ADD5T0G
