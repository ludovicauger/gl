      SUBROUTINE ESPNSDE0AD(KM,KFIELD,PF,PNSD)


      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2MG
      USE YEMGEO   , ONLY : EYWN

#ifdef DOC

!**** *ESPNSDE0* - Compute North-South derivative in spectral space

!     Purpose.
!     --------
!        In Laplace space compute the the North-south derivative

!**   Interface.
!     ----------
!        CALL ESPNSDE0(KM,KFIELD,PF,PNSD)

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
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from SPNSDE of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PF(NDGLSUR,2*KFIELD),PNSD(NDGLSUR,2*KFIELD)


!     ------------------------------------------------------------------

!*       1.    COMPUTE NORTH SOUTH DERIVATIVE.
!              -------------------------------


      DO JN=1,NCPL2MG(KM),2
        IN=(JN-1)/2
        ZIN=REAL(IN)*EYWN
        DO JF=1,2*KFIELD
          PF(JN+1,JF) =PF(JN+1,JF)-ZIN* PNSD(JN  ,JF)
          PF(JN  ,JF) =PF(JN  ,JF)+ZIN* PNSD(JN+1,JF)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNSDE0AD
