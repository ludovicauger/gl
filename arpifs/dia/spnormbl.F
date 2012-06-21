      SUBROUTINE SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

      USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NUMP
      USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
      USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LMLTTH

#ifdef DOC

!**** *SPNORMBL* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space

!**   Interface.
!     ----------
!        *CALL* *SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PSN(NFLEV,NUMP)   : spectrum at constant n             (output)
!        PSM(NFLEV,NUMP)   : spectrum at constant m             (output)
!        KLEV              : level of computation                (input)
!        PMET(0:NSMAX)     : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls SPNORMBM.
!            USER_CLOCK
!      Called by SPNORM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 97-02-02 L.Isaksen   Merged with Message Passing code
!        D Dent   : 97-10-03 replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL PX(KFLSUR,NSPEC2)
      REAL PSN(KFLEV,NUMP)
      REAL PSM(KFLEV,NUMP)
      REAL PMET(0:NSMAX)
      CHARACTER*8 CLINFO
      EXTERNAL SPNORMBM

!     ------------------------------------------------------------------

!*       1.    Call SPNORMBM.
!              --------------

      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(98,CLINFO)
      ENDIF
      M=0
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
          CALL TSKSTART(NTSKCA(1,JROC),
     &           SPNORMBM,PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)
        ENDDO

        CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)
      ENDIF
      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(99,CLINFO)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPNORMBL
