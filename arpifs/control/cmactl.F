      SUBROUTINE CMACTL


      USE YOMCT0   , ONLY : NCONF
      USE YOMNMIA  , ONLY : LNMI     ,LNLNMI
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *CMACTL*  - NORMAL MODE INITIALIZATION

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CMACTL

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
!        Original : 87-10-15
!        F.Rabier : 91-08-30 : NEW CALL TO NNMI2
!        M. Fisher       : 95-04-20 : added calls to ABORT 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    LINEAR NORMAL MODE INITIALIZATION.
!              ----------------------------------

      IF (LNMI) THEN
        IF (NCONF.EQ.201.OR.NCONF.EQ.121
     &   .OR.NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621
     &   .OR.NCONF.EQ.821) THEN
! option 1 of NNMI2 : linear initialisation (MOPRJ with KMO=1)
          CALL NNMI2TL(1)
        ELSE
          WRITE (NULOUT,*) 'LNMI.EQ..TRUE. IS INCOMPATIBLE WITH NCONF'
          CALL ABOR1('CMACTL: ABOR1 CALLED')
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       2.    NON-LINEAR NORMAL MODE INITIALIZATION.
!              --------------------------------------

      IF (LNLNMI) THEN
        IF (NCONF.EQ.201.OR.NCONF.EQ.121
     &   .OR.NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621
     &   .OR.NCONF.EQ.821) THEN
! option 2 of NNMI2 : NITNMI iterations of 2D NMI sheme
          CALL NNMI2TL(2)
        ELSEIF (NCONF.EQ.1
     &   .OR.NCONF.EQ.101.OR.NCONF.EQ.151.OR.NCONF.EQ.131
     &   .OR.NCONF.EQ.401.OR.NCONF.EQ.501.OR.NCONF.EQ.601
     &   .OR.NCONF.EQ.801.OR.NCONF.EQ.351) THEN
          CALL NNMI3TL
        ELSE
          WRITE (NULOUT,*) 'LNLNMI.EQ..TRUE. INCOMPATIBLE WITH NCONF'
          CALL ABOR1('CMACTL: ABOR1 CALLED')
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CMACTL
