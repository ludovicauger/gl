      SUBROUTINE ESPCMAD(CDCONF)

!**** *ESPCMAD* - Multi-tasking interface to ESPC.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ESPC  single-tasked if
!        multi-tasking not requested) - adjoint

!**   Interface.
!     ----------
!        *CALL* *ESPCMAD

!        Explicit arguments :
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ESPCAD  - spectral calculations for Aladin
!     ----------  INCINT  - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-02-15 A. Horanyi multitasking along M 
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NUMP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    LOOP OVER PACKS OF MERIDIONAL WAVENUMBER
!              -----------------------------------------

 100  CONTINUE
      ICOUNT   =INCINT(M,1)
      CALL GSTATS(36,0)
      IF(ICOUNT .LE.NUMP) THEN
        IM=MYMS(ICOUNT)
        CALL ESPCAD(CDCONF,IM)
        GO TO 100
      ENDIF
      CALL GSTATS(36,1)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPCMAD

