      SUBROUTINE CMACAD


      USE YOMCT0   , ONLY : NCONF
      USE YOMNMIA  , ONLY : LNMI     ,LNLNMI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT1   , ONLY : N1SDI
      USE YOMVAR   , ONLY : LTRREF   ,LOBSNMI

#ifdef DOC

!**** *CMACAD*  - ADJOINT OF NORMAL MODE INITIALIZATION

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CMACAD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!              Original      : 87-10-15
!   F.Rabier and J.N Thepaut : 91-01-15 (management of simulated observations)
!   M. Fisher                : 95-04-20 : added calls to ABORT
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!   1 : configuration of WRTRA      write (read) the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

!      -----------------------------------------------------------

!*       2.    NON-LINEAR NORMAL MODE INITIALIZATION.
!              --------------------------------------

      IF (LNLNMI) THEN

        IF (NCONF.EQ.1.OR.NCONF.EQ.101.OR.NCONF.EQ.151.OR.NCONF.EQ.131
     &   .OR.NCONF.EQ.401.OR.NCONF.EQ.501.OR.NCONF.EQ.601
     &   .OR.NCONF.EQ.801.OR.NCONF.EQ.351) THEN
          CALL NNMI3AD
          IF (LOBSNMI) THEN
!   ----- read observations at the very initial step ---------

            WRITE(0,FMT='('' READ OBSERVATIONS BEFORE NMI '')')
            LTRREF=.TRUE.

            CALL STEPO('B00000000')
            CALL COSTRA
            LTRREF=.FALSE.

          ENDIF
        ELSEIF (NCONF.EQ.201.OR.NCONF.EQ.121
     &   .OR.NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621
     &   .OR.NCONF.EQ.821)THEN
          CALL NNMI2AD(2)
        ELSE
          WRITE (NULOUT,*) 'LNLNMI.EQ..TRUE. INCOMPATIBLE WITH NCONF'
          CALL ABOR1('CMACAD: ABOR1 CALLED')
        ENDIF
      ENDIF
!      -----------------------------------------------------------

!*       1.    LINEAR NORMAL MODE INITIALIZATION.
!              ----------------------------------

      IF (LNMI) THEN
        WRITE(UNIT=NULOUT,FMT='(
     &   '' LINEAR NORMAL MODE INITIALISATION ADJOINT '')')
        IF (N1SDI.EQ.1) CALL SPNORM(0)
        IF (NCONF.EQ.201.OR.NCONF.EQ.121
     &   .OR.NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621
     &   .OR.NCONF.EQ.821)THEN
          CALL NNMI2AD(1)
        ELSE
          WRITE (NULOUT,*) 'LNMI.EQ..TRUE. IS INCOMPATIBLE WITH NCONF'
          CALL ABOR1('CMACAD: ABOR1 CALLED')
        ENDIF
        IF (N1SDI.EQ.1) CALL SPNORM(0)
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CMACAD
