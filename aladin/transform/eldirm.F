      SUBROUTINE ELDIRM(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELDIRM* - Multi-tasking interface to ELDIR.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELDIR single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ELDIRM(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :
!        --------------------
!                              CDCONF: configuration
!                              KWORK : size of the work array for FFT99
!                              PLPBUF: IO buffer
!                              KLENB : first dimension of IO buffer


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELDIR - Direct Fourier Tranform
!     ----------  INCINT - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-07
!        Checked  : 95-06-06  F90-LD
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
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
        CALL ELDIR(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
        IF (LMLTTH) THEN
          CALL BUFUSER(77,IM)
        ENDIF
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDIRM
