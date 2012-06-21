      SUBROUTINE SPCSI(CDCONF,KM,KSTA,KEND,LDONEM,KSPEC2V,PSPVORG,
     &                 PSPDIVG,PSPTG,PSPSPG)


      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NPROCM   ,NPTRSV   ,
     &            NPTRSVF  ,NPSP
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : ROMEGA
      USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSIDG    ,
     &            LSITRIC  ,NSTART
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : SCGMAP   ,SIRDEL   ,SIMO     ,SIMI     ,
     &            SIVP     ,SIHEG    ,SIHEG2   ,SITRICA  ,SITRICB  ,
     &            SITRICC  ,NLOSP    ,TDT      ,BETADT   ,VESL     ,
     &            XIDT     ,LIMPF
      USE YOMLAP   , ONLY : NVALUE   ,NSE0     ,RLAPDI   ,RLAPIN
      USE YOMGEM   , ONLY : RSTRET
      USE YOMNMIA  , ONLY : LNMIRQ
      USE YOMVAR   , ONLY : LJC
      USE YOMJG    , ONLY : LFGNMI
      USE YOMMASS  , ONLY : XMSPT0   ,GMASSI   ,GMASS0   ,GMASS9   ,
     &            LMASCOR  ,LMASPRT

#ifdef DOC

!**** *SPCSI* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSI(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Last column processed
!                              LDONEM  - T if only one m if processed
!                              KSPEC2V - Wave space dimensioning 
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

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
!        Original : 87-11-24 (before 1997 spcsi.F was part of spc.F)
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!        Modified JAN 1994 by D GIARD: CDCONF='I'.
!        Modified JAN 1994 by K. YESSAD: semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        Modified 95-02-06 by C. Temperton: semi-implicit Coriolis term,
!           real/imag parts stored in conventional order in work arrays
!        K. YESSAD (MARCH 1995):
!            - Optimisation of semi-implicit scheme if variable decentering
!              and remove of IMSL routines.
!            - Use new array NSE0 (of YOMLAP) to define IS0.
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-04-16 by C. Temperton: "alternative averaging" in  
!                                           two-time-level scheme
!        Modified 96-05-16 by C. Temperton: new semi-implicit solver
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        Modified 12/12/96 by L.Isaksen: Merged with message passing
!                                        version. Renamed and recoded.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      CHARACTER*1,INTENT(IN) :: CDCONF
      INTEGER,INTENT(IN) :: KM,KSTA,KEND
      LOGICAL,INTENT(IN) :: LDONEM
      REAL,INTENT(INOUT) :: PSPVORG(:,:)
      REAL,INTENT(INOUT) :: PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG  (:,:)
      REAL,INTENT(INOUT) :: PSPSPG (:)
      END SUBROUTINE SPCSI
