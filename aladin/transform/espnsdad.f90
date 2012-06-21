      SUBROUTINE ESPNSDAD(KM,KFIELD,PF,PNSD)


      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M
      USE YEMGEO   , ONLY : EYWN

#ifdef DOC

!**** *ESPNSDAD* - Compute North-South derivative in spectral space -- adjoint

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL ESPNSDAD(KM,KFIELD,PF,PNSD)

!        Explicit arguments :  KM -zonal wavenumber
!        --------------------  KFIELD - number of fields
!                              PF  (NDGLSUR,2*KFIELD) - input field
!                              PNSD(NDGLSUR,2*KFIELD) - N-S derivative

!        Implicit arguments :  YOMLAP
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from ESPNSDE of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PF(NDGLSUR,2*KFIELD),PNSD(NDGLSUR,2*KFIELD)

!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


      DO JN=1,NCPL2M(KM),2
        IN=(JN-1)/2
        ZIN=REAL(IN)*EYWN
        DO JF=1,2*KFIELD
          PF(JN+1,JF) =PF(JN+1,JF)-ZIN* PNSD(JN  ,JF)
          PF(JN  ,JF) =PF(JN  ,JF)+ZIN* PNSD(JN+1,JF)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNSDAD
