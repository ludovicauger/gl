      SUBROUTINE SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,
     & PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,LDINOR,LDSPOR)


      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULERR
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVL   ,NFLEVG   ,NSMAX    ,NSPECG   ,NSPEC2G  ,
     &            NSPEC2   ,NS3D     ,NS2D     ,LGPQ     ,LSPQ     ,
     &            LSPL     ,LSPI     ,LGPQIN
      USE YOMCST   , ONLY : R
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,NPRINTLEV,
     &            LMESSP   ,LGPOROG
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNFGI   ,CFNANI
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,
     &            NGRBLNSP ,NGRBD
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITIN ,MYPROC   ,MYSETB   ,
     &            NSTRIN   ,NFLDIN   ,NPROCM   ,NPTRLL   ,NBSETLEV ,
     &            NBSETSP  ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G

#ifdef DOC

!**** *SUSPECG*  - Initialize the spectral fields from GRIB.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPECG(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 5 the CFNPL file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.  GRIBEX - GRIB decoding routine
!     ----------  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC and CPREP1)
!        R. El Khatib : 95-01-31 new option KFILE=5
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        J.N Thepaut : 96-01-31 new option KFILE=6,7
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSPD(:,:),PSPSVD(:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
      END SUBROUTINE SUSPECG
