      SUBROUTINE ELDIRMAD(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELDIRMAD* - Multi-tasking interface to ELDIRAD.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELDIRAD single-tasked if
!        multi-tasking not requested) - adjoint

!**   Interface.
!     ----------
!        *CALL* *ELDIRMAD(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :
!        --------------------
!                              CDCONF: configuration
!                              PLPBUF: IO buffer
!                              KLENB : first dimension of IO buffer
!                              KWORK : size of the work array for FFT99


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELDIRAD - Direct Fourier Tranform (adjoint)
!     ----------  INCINT - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12   A. Horanyi: rewrite transforms
!                              according to ARPEGE (based on ELDIRM)

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NUMP
      USE YOMLAP   , ONLY : MYMS
      USE YOMMUL   , ONLY : M
      USE YOMCT0   , ONLY : LMLTTH
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

      IMPLICIT LOGICAL (L)

      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZBUF(KLENB,NDGL)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!*       1.    LOOP OVER MERIDIONAL WAVENUMBER M
!              ---------------------------------

 100  CONTINUE
      ICOUNT=INCINT(M,1)
      IF(ICOUNT.LE.NUMP) THEN
        IM=MYMS(ICOUNT)
        IF (LMLTTH) THEN
          CALL BUFUSER(76,IM)
        ENDIF
        CALL ELDIRAD(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
        IF (LMLTTH) THEN
          CALL BUFUSER(77,IM)
        ENDIF
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDIRMAD

