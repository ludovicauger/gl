SUBROUTINE SUSPEC(LDFIRST,KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,&
 &PSPW,PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,PSPUB,PSPVB,LDINOR,&
 &LDSPOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LARPEGEF ,LRETC    ,LMESSP   ,&
            &LNHDYN,   N3DINI   ,LRETCFOU, LBLEND
USE YOMCT0B  , ONLY : LECMWF
USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,&
            &SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,&
            &SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,&
            &SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2   ,LSPQ     ,&
            &LSPO3    ,LSPL     ,LSPI     

#ifdef DOC

!**** *SUSPEC*  - Routine to initialize the spectral fields of the model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUSPEC(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read (bias, for recursive dfi)
!               KFILE = 5 the CFNPL  file is read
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

!     Externals.  SUSPECB - initialize 2D model
!     ----------  SUSPECADM - initialize from ARPEGE file
!                 SUSPECG - initilaize from GRIB file
!                 SUOROG  - initialize gridpoint orography
!                 SUSPECTC- initialize transmis.coef.for simpl.rad.scheme
!                 SUSPECTCFOU- initialize Fou.transmis.coef.for simpl.rad.scheme

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-14
!        Modification : 90-08  (Yves Bouteloup *EERM/CRMD*)
!                       use of *FA* file
!      Modified 91-02-28 by Michel Deque (Relaxation of deep soil values)
!        Christain Blondin : 90-12-25 : PHYSICS field initialization
!        Bill Heckley      : 90-09-06 : option to read from any of the
!                                       spectral files, depending on the
!                                       argument KFILE
!        Modified 91-09-25 by A.Lasserre-Bigorry and M. Deque (scalar variables)
!        modified by M. Deque 91-10-01 (polar values for VCLIP;
!                            default values for VCLIN, VARSF(6) and VARSF(7)
!        Modified 91-11-25 by M.Hamrud (split into SUSPEC and SUGRIDF)
!        Modified 92-02-12 by R. El Khatib (Check file *FA* with namelist)
!        Modified 92-09-15 by F. Taillefer (Start with climatologic file).
!        Modified 93-04-13 by L. Labbe (Initialize grid-point orography for
!                                       2D models)
!        Modified 93-05-15 by M. Hamrud (Initialize from GRIB file)
!        Modified 93-08-24 by D. Giard (KFILE=3)
!        Modified 93-08-24 by R. El Khatib (KFILE=5)
!        Modified 95-06-06 by L. Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified 95-12-12 by M.Hamrud (Initialize NFLEVL+1 -NFLSUR)
!        Modified 96-03-01 by P.Courtier (Bugfix i s.w.)
!        Modified 97-09-18 by G.Mozdzynski Support artificial data (N3DINI=1)
!        Modified 96-11-25 by M.Janiskova (Initialize transmission coef.
!                                          for simplified radiation scheme
!        Modified 98-02-11 by R. El Khatib (Move SUEOROG inside SUOROG)
!        Modified 98-04-01 by R. El Khatib (remove LELAM)
!        Modified 97-11-28 by E. Holm (Ozone included)
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-04-16 by R. El Khatib suspecasm+dm => suspeca + suspecabld
!        Modified 00-04-18 by M. SZCZECH: spectral thermodynamic ozon
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     DUMMY LOGICAL SCALARS
LOGICAL LDFIRST
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B :: PSPT  (:,:),PSPQ  (:,:)
REAL_B :: PSPO3 (:,:),PSPW  (:,:)
REAL_B :: PSPS  (:,:),PSPSPD(:,:)
REAL_B :: PSPSVD(:,:)
REAL_B :: PSPSV (:,:,:)
REAL_B :: PSPSP (:),PSPOR(:)
REAL_B :: PSPUB (:),PSPVB(:)

END SUBROUTINE SUSPEC
