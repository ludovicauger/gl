SUBROUTINE SPCHAD(CDCONF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,LMLTSK
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC

#ifdef DOC

!**** *SPCHAD* - Caller for spectral space computations - adjoint

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call SPCMAD - multi-tasking interface
!        to spectral space computations.

!**   Interface.
!     ----------
!        *CALL* *SPCHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SPCMAD          - spectral space computations
!     ----------  
!                  SPC2MAD         - spectral space computations - 2D


!                  Called by STEPOAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 93-03-01
!        K. Yessad  : 93-03-18 Add extra horizontal diffusion.
!        L. Labbe   : 93-04-28 NCONF=821 = 2D model
!        K. Yessad  : 94-03-15 All spectral computations now multitasked
!                              on zonal wave nomber m.
!        L. Isaksen : 96-02-20 Adapted for Message Passing
!        L. Isaksen : 96-05-05 Data structure of ZSPxG arrays changed
!        D. Paradis : 96-10-17 Splitting spcdm in spcdmsi and spcdmhd
!        L. Isaksen : 96-12-12 Merge Message Passing with SH-memory
!        D. Dent    : 97-10-02 - replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE




CHARACTER*1 CDCONF

EXTERNAL SPCMAD,SPC2MAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D

!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTATIONS.
!              ---------------------------

!        1.1  Spectral computations multitasked on M (SPCMAD or SPC2MAD).

LL2D= NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
      &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
                    &.OR.NCONF/10 == 62.OR.NCONF/10 == 82


M=0

IF (LMLTSK) THEN

  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    NTSKCA(5,JROC)=NSTKSZ
    NTSKCA(7,JROC)=NSTKINC
    IF (LL2D) THEN
#ifdef SX4
      CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),SPC2MAD,CDCONF)
#else
      CALL TSKSTART(NTSKCA(1,JROC),SPC2MAD,CDCONF)
#endif
    ELSE
#ifdef SX4
      CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),SPCMAD,CDCONF)
#else
      CALL TSKSTART(NTSKCA(1,JROC),SPCMAD,CDCONF)
#endif
    ENDIF
  ENDDO

  IF (LL2D) THEN
    CALL SPC2MAD(CDCONF)
  ELSE
    CALL SPCMAD(CDCONF)
  ENDIF

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO

ELSE

  IF (LL2D) THEN
    CALL SPC2MAD(CDCONF)
  ELSE
    CALL SPCMAD(CDCONF)
  ENDIF

ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCHAD
