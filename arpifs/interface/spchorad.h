      SUBROUTINE SPCHORAD(CDCONF,KM,KSTA,KEND,PSPVOR,PSPDIV,PSPT,
     &                    PSPQ,PSPSV,PSPSP,PSPAUX,PSPTALLG)


      USE YOMMP    , ONLY : MYSETB   ,NPTRLL
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NSMAX    ,NUMP     ,LGPQ
      USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,NPROCB   ,LMESSP
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,
     &            RDISV    ,RDISP    ,RCORDIT  ,RDHU     ,TDT      ,
     &            LFREIN
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,
     &            RLAPDI   ,RLAPIN
      USE YOMNMIA  , ONLY : LNMIRQ
      USE YOMVAR   , ONLY : LJC
      USE YOMJG    , ONLY : LFGNMI
      USE YOMNUD   , ONLY : LNUDG

#ifdef DOC

!**** *SPCHORAD* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHORAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Last columns processed
!                              PSPVOR - Vorticity columns
!                              PSPDIV - Divergence columns
!                              PSPT   - Temperature columns
!                              PSPQ   - Humidity columns
!                              PSPSV  - Passive Scalar columns
!                              PSPSP  - Surface Pressure
!                              PSPAUX - Auxiliary Fields
!                              PSPTALLG - Temperature for all levels


!     Method.
!     -------
!      SPCHORAD  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETA only,
!                and NFLEVL depends on MYSETB only

!     Externals.
!     ----------
!        MXTURHD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-12-12  Based on spcad.F and spcdm.F plus 
!                               modifications by J.Latour

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1,INTENT(IN) :: CDCONF
      INTEGER,INTENT(IN)     :: KM,KSTA,KEND
      REAL,INTENT(INOUT)     :: PSPVOR(:,:)
      REAL,INTENT(INOUT)     :: PSPDIV(:,:)
      REAL,INTENT(INOUT)     :: PSPT  (:,:)
      REAL,INTENT(INOUT)     :: PSPQ  (:,:)
      REAL,INTENT(INOUT)     :: PSPSV (:,:,:)
      REAL,INTENT(INOUT)     :: PSPSP (:)
      REAL,INTENT(INOUT)     :: PSPAUX(:,:,:)
      REAL,INTENT(IN)        :: PSPTALLG(:,:)
      END SUBROUTINE SPCHORAD
