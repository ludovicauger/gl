SUBROUTINE SUSPSP(PSPSP)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NDGLG
USE YOMCT0   , ONLY : NPROC    ,LELAM    ,LMESSP   ,NPRTRV   ,NPRTRW
USE YOMDYN   , ONLY : NLOSP
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NBSETSP
USE YOMGEM   , ONLY : NBDYSZ   ,NLOENG   ,NSTAGP   ,NGPTOT

#ifdef DOC

!**** *SUSPSP*  - Setup spectral surface pressure

!     Purpose.
!     --------
!         To possibly change spectral surface pressure in order to be
!         consistant with NLOSP.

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
!        (E)SPEREESM/DM
!        (E)REESPESM/DM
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
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B,    INTENT(INOUT) :: PSPSP (NSPEC2)

!     Z0SPSP : mean value of surface pressure
!     ISETW0 : Set-W processor owning wavenumber 0
!     IPRW0  : processor owning Surface pressure wavenumber 0
!     LLPSLN : .TRUE. to convert Ps into Ln(Ps)
!     LLLNPS : .TRUE. to convert Ln(Ps) into Ps

INTEGER_M :: ISETW0, IPRW0, ISEND, IRECV, JSETW, IPOSSP(NPRTRW+1), JGLG, JLON
INTEGER_M :: JK
LOGICAL   :: LLPSLN
LOGICAL   :: LLLNPS
REAL_B    :: Z0SPSP, ZBUF0(NPRTRW), ZREEL(NBDYSZ)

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

  IF (NLOSP == 0 .AND. Z0SPSP > 8.E+4_JPRB) THEN
    WRITE(NULOUT,*) ' *** SUSPSP PS ----> LN(PS) ***'
    LLPSLN=.TRUE.
    LLLNPS=.FALSE.
  ELSEIF(NLOSP == 1 .AND. Z0SPSP < 8.E+4_JPRB) THEN
    WRITE(NULOUT,*) ' *** SUSPSP LN(PS) ----> PS ***'
    LLLNPS=.TRUE.
    LLPSLN=.FALSE.
  ELSE
    LLLNPS=.FALSE.
    LLPSLN=.FALSE.
  ENDIF
  IF (LLPSLN .OR. LLLNPS) THEN

    IF (LMESSP) THEN

      IF (LELAM) THEN
        CALL ESPEREEDM(1,1,PSPSP,ZREEL)
      ELSE
        CALL SPEREEDM(1,1,PSPSP,ZREEL)
      ENDIF
      DO  JK=1,NGPTOT
        IF (LLPSLN) THEN
          ZREEL(JK)=LOG(ZREEL(JK))
        ELSEIF(LLLNPS) THEN
          ZREEL(JK)=EXP(ZREEL(JK))
        ENDIF
      ENDDO
      IF (LELAM) THEN
        CALL EREESPEDM(1,1,PSPSP,ZREEL) 
      ELSE
        CALL REESPEDM(1,1,PSPSP,ZREEL) 
      ENDIF

    ELSE

      IF (LELAM) THEN
        CALL ESPEREESM(1,1,PSPSP,ZREEL)
      ELSE
        CALL SPEREESM(1,1,PSPSP,ZREEL)
      ENDIF
      DO JGLG=1,NDGLG
        DO JLON=1,NLOENG(JGLG)
          IF (LLPSLN) THEN
            ZREEL(JLON+NSTAGP(JGLG)) = LOG(ZREEL(JLON+NSTAGP(JGLG))) 
          ELSEIF(LLLNPS) THEN
            ZREEL(JLON+NSTAGP(JGLG)) = EXP(ZREEL(JLON+NSTAGP(JGLG)))
          ENDIF
        ENDDO
      ENDDO
      IF (LELAM) THEN
        CALL EREESPESM(1,1,PSPSP,ZREEL) 
      ELSE
        CALL REESPESM(1,1,PSPSP,ZREEL) 
      ENDIF

    ENDIF

  ENDIF

ENDIF


RETURN

END SUBROUTINE SUSPSP
