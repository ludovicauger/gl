SUBROUTINE SUSPSP(PSPSP)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NDGLG
USE YOMCT0   , ONLY : NPROC    ,LELAM    ,NPRTRV   ,NPRTRW
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NBSETSP
USE YOMGEM   , ONLY : NGPTOT

#ifdef DOC

!**** *SUSPSP*  - Setup spectral surface pressure

!     Purpose.
!     --------
!         To possibly change spectral surface pressure in order to be
!         Ln(Ps)

!**   Interface.
!     ----------
!        *CALL* *SUSPSP(.....)*

!        Explicit arguments :
!        --------------------
!        PSPSP : spectral surface pressure

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        (E)SPEREE
!        (E)REESPE
!        DISSPEC0
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-04-23 (from suspecasm/dm)
!        R. El Khatib : 01-08-07 Pruning options
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT/OUTPUT:
REAL_B,    INTENT(INOUT) :: PSPSP (NSPEC2)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IPOSSP(NPRTRW+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ISETW0 ! Set-W processor owning wavenumber 0
INTEGER_M :: IPRW0  ! processor owning Surface pressure wavenumber 0
INTEGER_M :: ISEND, IRECV, JK, JSETW

! * LOCAL REAL SCALARS:
REAL_B    :: Z0SPSP ! mean value of surface pressure

! * LOCAL REAL ARRAYS:
REAL_B    :: ZBUF0(NPRTRW), ZREEL(NGPTOT)

!-----------------------------------------------------------

IF (NBSETSP == MYSETV) THEN

!*  1. Locate and find mean value of surface pressure

  ISETW0=1
  CALL SET2PE(IPRW0,0,0,ISETW0,MYSETV)
  IF (MYPROC == IPRW0) THEN
    Z0SPSP=PSPSP(1)
  ENDIF

!*  2. Broadcast mean value of surface pressure    

  IF (NPRTRW > 1) THEN
    ISEND=0
    IRECV=1
    DO JSETW=1,NPRTRW+1
      IPOSSP(JSETW)=JSETW
    ENDDO
    IF (MYPROC == IPRW0) THEN
      ZBUF0(:)=Z0SPSP
      CALL DISSPEC0(MYPROC,MYSETV,1,ISEND,NPRTRW,1,IPOSSP,NPRTRW,ZBUF0)
    ELSE
      CALL DISSPEC0(IPRW0,MYSETV,1,IRECV,1,1,IPOSSP,NPRTRW,Z0SPSP)
    ENDIF
  ENDIF

!*  3. Change surface pressure if needed

  IF (Z0SPSP > 8.E+4_JPRB) THEN
    WRITE(NULOUT,*) ' *** SUSPSP PS ----> LN(PS) ***'
    IF (LELAM) THEN
      CALL ESPEREE(1,1,PSPSP,ZREEL)
    ELSE
      CALL SPEREE(1,1,PSPSP,ZREEL)
    ENDIF
    DO  JK=1,NGPTOT
      ZREEL(JK)=LOG(ZREEL(JK))
    ENDDO
    IF (LELAM) THEN
      CALL EREESPE(1,1,PSPSP,ZREEL) 
    ELSE
      CALL REESPE(1,1,PSPSP,ZREEL) 
    ENDIF
  ENDIF

ENDIF


RETURN

END SUBROUTINE SUSPSP
