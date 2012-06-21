      SUBROUTINE ESPNORMBM(PX,PSM,KLEV,PMET,KFLEV,KFLSUR)

      USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPEC2
      USE YOMMUL   , ONLY : M

#ifdef DOC

!**** *ESPNORMBM* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *ESPNORMBM(PX,PSM,KLEV,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PSM(KFLEV,0:NSMAX): spectrum at constant m              (output)
!        KLEV              : level of computation                (input)
!        PMET(0:NSMAX)     : metric                              (input)
!        KFLEV, KFLSUR     : First dimension of output and       (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls ESPNORMB.
!      Called by ESPNORMBE and ESPNORMBL.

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
!                   98-06-26 P.Neytchev  Updating the call of ESPNORMB
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PX(KFLSUR,NSPEC2)
      REAL PSM(KFLEV,0:NMSMAX)
      REAL PMET(0:NSMAX)

!     ------------------------------------------------------------------

!*       1.    CALL ESPNORMB.
!              -------------

      PSM=0.
 100  CONTINUE
      ICOUNT   =INCINT(M,1)
      IF(ICOUNT.LE.NMSMAX) THEN
        DO ILEV=1,KLEV
!         CALL ESPNORMB(PX,ICOUNT,ILEV,PSM,PMET,KFLEV,KFLSUR)
          CALL ESPNORMB(PX,ILEV,PSM,PMET,KFLEV,KFLSUR)
        ENDDO
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNORMBM
