SUBROUTINE SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,&
     &PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,LDINOR,LDSPOR)


#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULERR
USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NFLEVL   ,NFLEVG   ,&
            &NFGPUA   ,NSMAX    ,NSPECG   ,NSPEC2G  ,NSPEC2   ,&
            &NS3D     ,NS2D     ,LGPQ     ,LGPO3    ,LSPQ     ,&
            &LSPO3    ,LSPL     ,LSPI     ,LGPQIN   ,NFPASS  ,NFLSUR
USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,NPRTRW   ,LGPOROG ,&
            &LFULLIMP
USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,&
            &CFNFGI   ,CFNANI
USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,&
            &NGRBLNSP ,NGRBD    ,NGRBO3
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTRIN   ,&
            &NFLDIN   ,NINTYPE  ,NPROCM   ,NPTRLL   ,NBSETLEV ,&
            &NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMVFP   , ONLY : LSPINT
USE YOMFIMP  , ONLY : SPVORX, SPTX, SPSPX, SPDIVX
USE MPL_MODULE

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
!        M. Fisher : 97-05-01 Set PSPSV to zero
!        Modified 97-11-28 by E.Holm (Ozone included)
!        M. Hamrud : 98-05-20 Distribute GRIB decoding
!        M.Hamrud  : 98-08-10 Internal int. from low to high resolution
!        E.Holm    : 98-11-06 Ozone included in internal interpolation
!        D.Dent    : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     DUMMY LOGICAL SCALARS
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B :: PSPT  (:,:),PSPQ  (:,:)
REAL_B :: PSPO3 (:,:),PSPW  (:,:)
REAL_B :: PSPS  (:,:),PSPSPD(:,:)
REAL_B :: PSPSVD(:,:)
REAL_B :: PSPSV (:,:,:)
REAL_B :: PSPSP (:),PSPOR(:)


END SUBROUTINE SUSPECG
