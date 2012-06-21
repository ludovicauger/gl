      SUBROUTINE EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


      USE YOMLAP   , ONLY : MYMS
      USE YOMDIM   , ONLY : NSPEC2   ,NDGLG    ,NUMP
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOENG
      USE YOMGC    , ONLY : GM
      USE YEMDIM   , ONLY : NDGLSUR

#ifdef DOC

!**** *EUVGEOVD*  - Compute spectral Vor, Div & real mean wind 
!                   from spectral Vor, Div & real mean wind.
!                   WARNING : in output, PU,PV are changed into reduced wind !
!     Purpose.
!     --------
!
!**   Interface.
!     ----------
!        *CALL* *EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)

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
!        Original : 98-03-30 from espuvvd etc.
!     ------------------------------------------------------------------
#endif

      INTEGER, INTENT(IN) :: KFLSUR, KLEV
      REAL, INTENT(INOUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)
      REAL, INTENT(OUT)   :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
      REAL, INTENT(OUT)   :: PMEANU(KFLSUR), PMEANV(KFLSUR)

      END SUBROUTINE EUVGEOVD
