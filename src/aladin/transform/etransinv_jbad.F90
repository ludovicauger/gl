SUBROUTINE ETRANSINV_JBAD(YDGEOMETRY,KSCALE,PSPA3,PSPA2,PSPA1,PGP3,PGP2,YD_JB_STRUCT)

!**** *ETRANSINV_JBAD * - Inverse transforms for control vector Jb - adjoint

!     Purpose.  Perform inverse transform (spectral to gridpoint) - adjointed
!     --------

!**   Interface.  CALL ETRANSINV_JBAD(KSCALE,PSPA3,PSPA2,PSPA1,PGP2,PGP3)

!     ---------- 

!     Explicit arguments : 
!     --------------------
!        KSCALE  : wavelet scale
!        PSPA3   : 3D spectral data (output)
!        PSPA2   : 2D spectral data (output)
!        PSPA1   : 1D spectral data (output)
!        PGP2    : GP equiv of PSPA2 (input)
!        PGP3    : GP equiv of PSPA3 (input) 
!        Called by CVARGPAD.

!     Externals.
!     ----------
!     EINV_TRANSAD - adjoint inverse transforms (TAL library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer *Meteo-France/CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 05-05-24
!        05-Mar-06 : B.chapnik, phase w/CY30R2, adj. of splitting ZGP into PGP2 and PGP3     
!        A.Bogatchev : 25-Oct-2007 removing of severe breaks of coding rools
!        T. Montmerle (May 2011) : oopsimization
!        B. Bochenek (Apr 2015): Phasing: update
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMLUN   , ONLY : NULOUT
USE YOMJG, ONLY : TYPE_JB_STRUCT
USE YOM_GRIB_CODES  , ONLY : NGRBQ

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP3(:,:,:), PGP2(:,:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA3D)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(              YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA2D)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA1(YDGEOMETRY%YRDIMV%NFLSUR,             CVA_DATA%NVA1D)
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IOFF,IOFFLEV, JFIELD, JGFL, IRKQ
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPSCA(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPVOR(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPDIV(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZMEANU(:), ZMEANV(:)

!     ------------------------------------------------------------------

#include "einv_transad.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
! & NFTHER=>YDDIMF%NFTHER, &
 & NSPEC2=>YDDIM%NSPEC2, NPROMA=>YDDIM%NPROMA, &
 & NFLSUR=>YDDIMV%NFLSUR, NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NBSETLEV=>YDMP%NBSETLEV, NBSETSP=>YDMP%NBSETSP, NRESOL=>YDDIM%NRESOL)
!     ------------------------------------------------------------------

!     -----------------------------------
!*    1. Miscellaneous consistency checks
!     -----------------------------------
!!!First get some information
JGFL=0
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IF ((YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL).OR.&
    & (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL))  THEN
    JGFL=JGFL+1
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IRKQ=JGFL ! Rank of Q among the GFLs included in the control v.
    ENDIF
  ENDIF
ENDDO

IF (KSCALE /= 0) THEN
!cf waiting for Alex and Loik (and someone nice to code all this...)
  CALL ABOR1('ETRANSDIR_JB: LAM wavelets not yet supported')
ENDIF
IF (JGFL /= 1) THEN
  WRITE(NULOUT,*) ' Number of GFL fields in Jb = ',JGFL,' SUSPICIOUS '
  CALL ABOR1('ETRANSDIR_JB: Unexpected number of spectral GFL variables in Jb')
ENDIF
!IF (SIZE(PSPA3,3) < 2+NFTHER+JGFL) THEN
IF (SIZE(PSPA3,3) < CVA_DATA%NVA3D) THEN
  WRITE(NULOUT,*) ' Third dimension of PSPA3 is ',SIZE(PSPA3,3),' while it should '&
   &'at least be ',CVA_DATA%NVA3D
  CALL ABOR1('ETRANSDIR_JB: Too few spectral fields declared in Jb buffer ')
ENDIF
IF (CVA_DATA%NVA1D < 2) CALL ABOR1('ETRANSDIR_JB: nva1d too small ')

!     -----------------------------------
!*    2. Allocations for local arrays
!     -----------------------------------

! all fields go into zspsca, so vor div and mean u/v are not needed
!ALLOCATE(ZSPVOR(NFLEVL,NSPEC2))
!ALLOCATE(ZSPDIV(NFLEVL,NSPEC2))
ALLOCATE(ZSPSCA(4*NFLEVL+1,NSPEC2))
ALLOCATE(ZMEANU(NFLEVL))
ALLOCATE(ZMEANV(NFLEVL))
ALLOCATE(IVSETSC(4*NFLEVL+1))
!! allocating zgp with respect to the sizes of PGP2 and 3
ALLOCATE(ZGP(SIZE(PGP3,1),SIZE(PGP3,2)+SIZE(PGP2,2),SIZE(PGP3,3)))
ZGP(:,:,:) = 0.0_JPRB

IVSETSC(1:NFLEVL) = NBSETLEV(1:NFLEVL)
IOFFLEV = NFLEVL
IVSETSC(IOFFLEV+1:IOFFLEV+NFLEVL) = NBSETLEV(1:NFLEVL)
IOFFLEV = IOFFLEV + NFLEVL
IVSETSC(IOFFLEV+1:IOFFLEV+NFLEVL) = NBSETLEV(1:NFLEVL)
IOFFLEV = IOFFLEV + NFLEVL
IVSETSC(IOFFLEV+1:IOFFLEV+NFLEVL) = NBSETLEV(1:NFLEVL)
IOFFLEV = IOFFLEV + NFLEVL
IVSETSC(IOFFLEV+1) = NBSETSP

!     -----------------------------------------------------------
!*    5. copy of the GP inputs PGP3 and PGP2 into ZGP which is transformed by EINV_TRANSAD
!     -----------------------------------------------------------
!!!!B.C no more gp_offsets => no more check (will have to fix that)

! in the PGP output, care must be taken that all fields are stored according to gp_offsets
! which is called by cvargptl/ad
! we check this here for security as well (what an incredibly bug-proof code ...)

!CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISP)
!IF ((IVOR/=1).OR.(IDIV/=1+NFLEVG).OR.(IT/=1+2*NFLEVG).OR.(IQ/=1+3*NFLEVG).OR.&
! &(IO3/=NUNDEFLD).OR.(ISP/=1+4*NFLEVG)) THEN
!  CALL ABOR1('ETRANSINV_JBAD: Probably bad addresses into PGP - ejgnrgg* would fail ')
!ENDIF
!     get from ZGP into input arrays

ZGP(:,1:NFLEVG*CVA_DATA%NVA3D,:) = PGP3(:,1:NFLEVG*CVA_DATA%NVA3D,:)
ZGP(:,NFLEVG*CVA_DATA%NVA3D+1:NFLEVG*CVA_DATA%NVA3D+CVA_DATA%NVA2D,:) = PGP2(:,1:CVA_DATA%NVA2D,:)
!     -----------------------------------
!*    4. Spectral transforms using TAL
!     -----------------------------------

CALL EINV_TRANSAD(PSPSCALAR=ZSPSCA(:,:),&
   & KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=IVSETSC,PGP=ZGP(:,:,:))

!     ----------------------------------------------
!*    3. Transfer into working arrays for transforms
!     ----------------------------------------------

! order following sualspajb and pointers into Jb spectral buffers
! this could have been done easier using directly spa3jb and its pointers, but ... ?

! vortivity
PSPA3(1:NFLEVL,:,1) = ZSPSCA(1:NFLEVL,:)
! divergence
IOFFLEV = NFLEVL
PSPA3(1:NFLEVL,:,2) = ZSPSCA(IOFFLEV+1:IOFFLEV+NFLEVL,:)
! temperature
IOFFLEV = IOFFLEV + NFLEVL
PSPA3(1:NFLEVL,:,3) = ZSPSCA(IOFFLEV+1:IOFFLEV+NFLEVL,:)
! specific humidity
IOFFLEV = IOFFLEV + NFLEVL
!IOFF = 2+NFTHER
IOFF=3
PSPA3(1:NFLEVL,:,IOFF+IRKQ) = ZSPSCA(IOFFLEV+1:IOFFLEV+NFLEVL,:)
! surface pressure
IOFFLEV = IOFFLEV + NFLEVL
PSPA2(:,1) = ZSPSCA(IOFFLEV+1,:)

! needless as long as u and v are not required in the transforms
!PSPA1(:,1) = ZMEANU(:)
!PSPA1(:,2) = ZMEANV(:)


IF (ALLOCATED(ZSPVOR)) DEALLOCATE(ZSPVOR)
IF (ALLOCATED(ZSPDIV)) DEALLOCATE(ZSPDIV)
IF (ALLOCATED(ZSPSCA)) DEALLOCATE(ZSPSCA)
IF (ALLOCATED(ZMEANU)) DEALLOCATE(ZMEANU)
IF (ALLOCATED(ZMEANV)) DEALLOCATE(ZMEANV)

IF (ALLOCATED(IVSETSC)) DEALLOCATE(IVSETSC)
IF (ALLOCATED(ZGP))     DEALLOCATE(ZGP)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINV_JBAD
