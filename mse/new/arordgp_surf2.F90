SUBROUTINE ARORDGP_SURF2(KTAG,CDHMODE,KGPTOT,PGPTOT,KOFFSET,KLUOUT,KGPTOTG,PGPTOTG)
 
!**** *ARORDGP_SURF*  - 
 
!     Purpose.
!     --------
!     Split a global array in a local array for the actual proc   
 
!**   Interface.
!     ----------
!        *CALL* *ARORDGP_SURF*

!        Explicit arguments :
!        --------------------
 
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!           Processor communication routines

!     Reference.
!     ----------

!     Author.
!     -------
!         S.Malardel *METEO-FRANCE*

!     Modifications.
!     --------------
!         P.Marguinaud 20-Jul-2010 Change interface to distribute fields

!     ------------------------------------------------------------------
 
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
 

!*      0.1   Declarations of arguments
 
IMPLICIT NONE

INTEGER,INTENT(IN) :: KTAG
CHARACTER(LEN=6),  INTENT(IN) :: CDHMODE          ! IO MODE
INTEGER,INTENT(IN) :: KGPTOT           ! SIZE OF PGPTOT
INTEGER,INTENT(IN) :: KOFFSET          ! offset for this proc
INTEGER,INTENT(IN) :: KLUOUT           ! output listing unit
REAL,   INTENT(OUT):: PGPTOT(KGPTOT)   ! array with only the
                                                  !data for this proc
INTEGER,INTENT(IN), OPTIONAL :: KGPTOTG    ! SIZE OF PGPTOTG
REAL,   INTENT(IN), OPTIONAL :: PGPTOTG(:) ! array containing 
                                                  !all the data

!     ------------------------------------------------------------------

REAL     :: ZHOOK_HANDLE
INTEGER  :: JI

#include "disgrid_surf_ext2.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF(LHOOK) CALL DR_HOOK('ARORDGP_SURF',0,ZHOOK_HANDLE)

IF (CDHMODE == 'RUN   ') THEN
 
  CALL DISGRID_SURF_EXT2(KTAG,PGPTOT,KGPTOTG,PGPTOTG)
 
ELSEIF (CDHMODE == 'PRE   ') THEN
 
  DO JI = 1, KGPTOT
    PGPTOT(JI) = PGPTOTG(KOFFSET+JI)
  ENDDO
 
ELSE
 
  WRITE(KLUOUT,*) ' '
  WRITE(KLUOUT,*) ' IO MODE DOES NOT EXIST YET'
  CALL ABOR1(' ARORDGP_SURF: IO MODE DOES NOT EXIST YET')
 
ENDIF

!     ------------------------------------------------------------------
IF(LHOOK) CALL DR_HOOK('ARORDGP_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE ARORDGP_SURF2
