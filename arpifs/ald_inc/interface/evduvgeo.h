      SUBROUTINE EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


      USE YOMLAP   , ONLY : MYMS
      USE YOMDIM   , ONLY : NSPEC2   ,NDGLG    ,NUMP     ,NLEI2
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOENG
      USE YOMGC    , ONLY : GM
      USE YEMDIM   , ONLY : NDGLSUR

#ifdef DOC

!**** *EVDUVGEO*  - Compute spectral geographical wind from spectral Vor, Div & real mean wind.

!     Purpose.
!     --------
!
!**   Interface.
!     ----------
!        *CALL* *EVDUVGEO(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           KFLSUR : overdimension for levels
!           KLEV   : actual number of levels
!           PVOR   : Vorticity
!           PDIV   : Divergence
!           PMEANU : Mean U
!           PMEANV : Mean V
!           PU     : Geographical wind along X axis
!           PV     : Geographical wind along Y axis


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
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espvduv etc.
!     ------------------------------------------------------------------
#endif

      INTEGER, INTENT(IN)  :: KFLSUR, KLEV
      REAL, INTENT(IN)  :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
      REAL, INTENT(IN)  :: PMEANU(KFLSUR), PMEANV(KFLSUR)
      REAL, INTENT(OUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)

      END SUBROUTINE EVDUVGEO
