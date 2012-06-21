      SUBROUTINE INIPEX(KGL,LDPOLE,KDGL,KDGSUR,KX,KY)
#ifdef DOC

!      Purpose.
!      --------
!               Computes intermediate quantities for call to EXTPOLB.

!      Group: adiab
!      ------

!**   Interface.
!     ----------
!       *CALL*  *INIPEX(...)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KGL     - Latitude currently used.
!          LDPOLE  - Switch for points at the poles.
!          KDGL    - Number of latitudes.
!          KDGSUR  - Number of "extra-latitudes"

!        OUTPUT:

!          KX      - Origin latitude where information is available.
!          KY      - Extra-latitude where information has to be copied.

!     Implicit arguments :
!     --------------------
!          None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CPG or CPG2

!     Reference.
!     ----------

!    Author.
!    -------
!        K. YESSAD
!        Original : 04-96

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      KX=-999
      KY=-999

      IF (LDPOLE) THEN
        IF (KGL.GE.1.AND.KGL.LE.(KDGSUR-1)) THEN
          KX=KGL
          KY=-KGL
        ELSEIF (KGL.GE.(KDGL+2-KDGSUR).AND.KGL.LE.KDGL) THEN
          KX=KGL
          KY=2*KDGL+2-KGL
        ENDIF
      ELSE
        IF (KGL.GE.1.AND.KGL.LE.KDGSUR) THEN
          KX=KGL
          KY=1-KGL
        ELSEIF (KGL.GE.(KDGL+1-KDGSUR).AND.KGL.LE.KDGL) THEN
          KX=KGL
          KY=2*KDGL+1-KGL
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INIPEX


