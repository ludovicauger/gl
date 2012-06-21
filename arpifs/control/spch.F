      SUBROUTINE SPCH(CDCONF)


      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,LMLTSK   ,LMLTTH
      USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC

#ifdef DOC

!**** *SPCH* - Caller for spectral space computations

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call SPCM - multi-tasking interface
!        to spectral space computations.

!**   Interface.
!     ----------
!        *CALL* *SPCH(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SPCM           - spectral space computations
!     ----------   BUFUSER        - Multi tasking trace history (Cray libs)
!                  SPC2M          - spectral space computations - 2D
!                  USER_CLOCK     - timing

!                  Called by STEPO and STEPOTL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 93-03-01
!        L. Labbe   : 93-04-15 - NCONF=821 barotropic model
!        K. Yessad  : 93-03-18 - Add extra horizontal diffusion.
!        K. Yessad  : 93-10-15 - semi-implicit computations
!                                with not reduced divergence.
!        K. Yessad  : 94-01-15 - semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        MPP Group  : 95-10-01 - Message Passing option added
!        L. Isaksen : 96-05-05 - Data structure of ZSPxG arrays changed
!        L. Isaksen : 96-12-12 - Merge Message Passing with SH-memory
!        D. Dent    : 97-10-02 - replace SECOND by USER_CLOCK
#endif
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*1 CDCONF

      CHARACTER*8 CLINFO

      EXTERNAL SPCM,SPC2M
!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTATIONS.
!              ---------------------------

!        1.1  Spectral computations multitasked on M (SPCM or SPC2M).

      LL2D= NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &      NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &                    .OR.NCONF/10.EQ.62.OR.NCONF/10.EQ.82

      IF (LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(70,CLINFO)
      ENDIF

      M=0

      IF (LMLTSK) THEN

        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
          IF (LL2D) THEN
            CALL TSKSTART(NTSKCA(1,JROC),SPC2M,CDCONF)
          ELSE
            CALL TSKSTART(NTSKCA(1,JROC),SPCM,CDCONF)
          ENDIF
        ENDDO

        IF (LL2D) THEN
          CALL SPC2M(CDCONF)
        ELSE
          CALL SPCM(CDCONF)
        ENDIF

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO

      ELSE

        IF (LL2D) THEN
          CALL SPC2M(CDCONF)
        ELSE
          CALL SPCM(CDCONF)
        ENDIF

      ENDIF

      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(71,CLINFO)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPCH
