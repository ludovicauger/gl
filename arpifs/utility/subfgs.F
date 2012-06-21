      SUBROUTINE SUBFGS

!**** *SUBFGS* - Routine to SUBSTRACT FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUBFGS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        F. RABIER  *ECMWF* (copied from ADDFGS)

!     Modifications.
!     --------------
!        Original : 94-06-24
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing


      USE YOMCT0   , ONLY : NSTART   ,NCNTVAR
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMVRTL  , ONLY : L801TL
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ   ,LNPROJ
      USE YOMJG    , ONLY : LJGBAL
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE FIRST GUESS (INITIAL POINT) TO THE SP3 ARRAYS
!           ------------------------------------------------------------

      ISTEP = NSTEP
      ISPLI=NSPLI
      NSTEP=NSTART
      IF ((NCNTVAR.EQ.2 .AND. .NOT.(LNMIRQ .OR. LNPROJ .OR. LJGBAL))
     &                                     .OR.L801TL) THEN
        NSTEP = NSTART - NITNMI
        NSPLI = 1
      ENDIF
      CALL STEPO('B00000000')
      NSTEP = ISTEP
      NSPLI=ISPLI

!     3-D FIELDS

      SPA3(:,:,:) = SPA3(:,:,:) - SP5A3(:,:,:)

!     2-D FIELDS

      SPA2(:,:) = SPA2(:,:) - SP5A2(:,:)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUBFGS

