      SUBROUTINE SPCHAD(CDCONF)


      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,LMLTSK   ,LMLTTH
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
!     ----------   BUFUSER         - Multi tasking trace history (Cray libs)
!                  SPC2MAD         - spectral space computations - 2D
!                  USER_CLOCK     - timing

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
      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*1 CDCONF

      CHARACTER*8 CLINFO

      EXTERNAL SPCMAD,SPC2MAD
!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTATIONS.
!              ---------------------------

!        1.1  Spectral computations multitasked on M (SPCMAD or SPC2MAD).

      LL2D= NCONF/100.EQ.2.OR.NCONF/10.EQ.12.OR.
     &      NCONF/10.EQ.32.OR.NCONF/10.EQ.42.OR.NCONF/10.EQ.52
     &                    .OR.NCONF/10.EQ.62.OR.NCONF/10.EQ.82

      IF (LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(86,CLINFO)
      ENDIF

      M=0

      IF (LMLTSK) THEN

        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
          IF (LL2D) THEN
            CALL TSKSTART(NTSKCA(1,JROC),SPC2MAD,CDCONF)
          ELSE
            CALL TSKSTART(NTSKCA(1,JROC),SPCMAD,CDCONF)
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

      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(87,CLINFO)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPCHAD
