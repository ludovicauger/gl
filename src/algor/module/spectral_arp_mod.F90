MODULE SPECTRAL_ARP_MOD

!   Author.
!   -------
!     Martin Leutbecher
!
!   Modifications.
!   -------------- 
!     Original      02-Jan-2009
!     M.Leutbecher  09-Jan-2009 parallelisation of rs2d/rs3d by zonal wavenumber
!     F.Bouttier    31-Jul-2012 added LAM support
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE SPECTRAL_FIELDS_MOD
USE SPECTRAL_FIELDS_DATA,ONLY: MYMS, LELAM, MYLEVS
USE RANDOM_NUMBERS_MIX
USE YOMDYN   , ONLY : TDT
USE YOMCST   , ONLY : RPI

IMPLICIT NONE
PRIVATE
PUBLIC SPECTRAL_ARP, ALLOCATE_ARP, DEALLOCATE_ARP, SET_ARP, SET_ARP2D, EVOLVE_ARP, SUM_ARPS, SET_SEED_ARP, &
     & EVOLVE_ARP_SPG,SPGSOLVER,SPGTRANS, CALC_CORR

TYPE SPECTRAL_ARP
  !
  !   spectral field sf containing the current state of the auto-regressive process
  !
  TYPE(SPECTRAL_FIELD) :: SF
  !
  !   spectral field sf containing the current state of sum of the 
  !   auto-regressive processes and switch if this should be activated
  !
  LOGICAL              :: LSUM
  TYPE(SPECTRAL_FIELD) :: SFSUM
  !
  !   master seed that generates all other seeds
  !
  INTEGER(KIND=JPIM)   :: ISEED0
  REAL(KIND=JPRB)      :: spgmu
  REAL(KIND=JPRB)      :: spglambda
  REAL(KIND=JPRB)      :: spgsigma
  REAL(KIND=JPRB)      :: sdevtot
  REAL(KIND=JPRB)      :: spgq
  REAL(KIND=JPRB)      :: spga_dt_max
  REAL(KIND=JPRB)      :: spga_dt_min
  !
  !   initial master seed that generates all other seeds (set by allocate_arp only)
  !
  INTEGER(KIND=JPIM)   :: ISEED0T0
  !
  !   seeds (global variable) for local randomNumberStreams
  !     (depending on [level] spherical harmonics index and field
  !
  INTEGER(KIND=JPIM),       DIMENSION(:,:),   POINTER :: iseed2d
  INTEGER(KIND=JPIM),       DIMENSION(:,:,:), POINTER :: iseed3d
  !
  !   (local) randomNumberStreams for the noise used in the AR(1) processes
  !
  TYPE(randomNumberStream), DIMENSION(:,:),   POINTER :: rs2d
  TYPE(randomNumberStream), DIMENSION(:,:,:), POINTER :: rs3d
  !
  !   standard deviation as function of [level,] total wavenumber and field
  !
  REAL(KIND=JPRB),          DIMENSION(:,:),   POINTER :: sdev2d
  REAL(KIND=JPRB),          DIMENSION(:,:,:), POINTER :: sdev3d
  !   
  !   switch for clipping and
  !   amplitude for clipping the noise (aclip) and for clipping the AR1 (aclipar) as function of [level,] total wavenumber and field
  !
  LOGICAL :: LCLIP
  REAL(KIND=JPRB),          DIMENSION(:,:),   POINTER :: aclip2d
  REAL(KIND=JPRB),          DIMENSION(:,:,:), POINTER :: aclip3d
  REAL(KIND=JPRB),          DIMENSION(:,:),   POINTER :: aclipar2d
  REAL(KIND=JPRB),          DIMENSION(:,:,:), POINTER :: aclipar3d
  !
  !   correlation between successive steps as function of [level,] total wavenumber and field
  !
  REAL(KIND=JPRB),          DIMENSION(:,:),   POINTER :: phi2d
  REAL(KIND=JPRB),          DIMENSION(:,:,:), POINTER :: phi3d
END TYPE SPECTRAL_ARP


! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE ALLOCATE_ARP(ydarp,ksmax,kmsmax,ks3d,ks2d,ks1d,kgrib,kseed,ldclip,ldsum)

TYPE (SPECTRAL_ARP), INTENT(OUT) :: ydarp
INTEGER(KIND=JPIM), INTENT(IN) :: ksmax, kmsmax, ks3d, ks2d, ks1d, kgrib(ks3d+ks2d), kseed
LOGICAL, OPTIONAL :: ldclip, ldsum

INTEGER(KIND=JPIM) :: inflevg,inflevl,ispec2,ispec2g
INTEGER(KIND=JPIM) :: js, jfld, jl, il
INTEGER(KIND=JPIM) :: jm, im, ijsg, ijs, jnx, ilenx
INTEGER(KIND=JPIM) :: jjj
LOGICAL            :: llclip, llsum

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:ALLOCATE_ARP',0,ZHOOK_HANDLE)

!
!    initial checks
!
IF (PRESENT(LDCLIP)) THEN
  LLCLIP=LDCLIP
ELSE
  LLCLIP=.FALSE.
ENDIF
YDARP%LCLIP=LLCLIP

IF (PRESENT(LDSUM)) THEN
  LLSUM=LDSUM
ELSE
  LLSUM=.FALSE.
ENDIF
YDARP%LSUM=LLSUM

YDARP%ISEED0=kseed
YDARP%ISEED0T0=kseed ! first seed, not changed by set_seed_arp
!
!   allocate the spectral field component and
!        initialize AR(1) with 0.
!
CALL ALLOCATE_SPEC(ydarp%sf,ksmax,kmsmax,ks3d,ks2d,ks1d,kgrib)
ydarp%sf = 0.0_JPRB
IF (LLSUM) THEN
  CALL ALLOCATE_SPEC(ydarp%sfsum,ksmax,kmsmax,min(1,ks3d),min(1,ks2d),min(1,ks1d),kgrib)
  ydarp%sfsum = 0.0_JPRB
ENDIF
!
!   some shortcuts
!
inflevg=ydarp%sf%nflevg
inflevl=ydarp%sf%nflevl
ispec2 =ydarp%sf%nspec2
ispec2g=ydarp%sf%nspec2g
!
!   allocate the seeds (version with one random number generator for each m-wavenumber)
!
ALLOCATE(ydarp%ISEED2D(          0:ksmax, ks2d))
ALLOCATE(ydarp%ISEED3D( inflevg, 0:ksmax, ks3d))
!   allocate the random streams
!     (local to each task)
!
if (ks2d>0) ALLOCATE(YDARP%RS2D(         ydarp%sf%nump, KS2D) )
if (ks3d>0) ALLOCATE(YDARP%RS3D(INFLEVL, ydarp%sf%nump, KS3D) )
!
!   initialize random streams with master seed
!
call set_seed_arp( ydarp, kseed)
!
!   allocate arrays for standard deviation and correlation time scale
!
IF (ks2d>0) THEN
  ALLOCATE( ydarp%sdev2d( 0:ksmax, ks2d ))
  ALLOCATE( ydarp%phi2d(  0:ksmax, ks2d ))
  IF (llclip) THEN
    ALLOCATE(ydarp%aclip2d(0:ksmax, ks2d ))
    ALLOCATE(ydarp%aclipar2d(0:ksmax, ks2d ))
  ENDIF
ENDIF
IF (ks3d>0) THEN
  ALLOCATE( ydarp%sdev3d(inflevg,0:ksmax, ks3d ))
  ALLOCATE( ydarp%phi3d( inflevg,0:ksmax, ks3d ))
  IF (llclip) THEN 
    ALLOCATE( ydarp%aclip3d(inflevg,0:ksmax, ks3d ))
    ALLOCATE( ydarp%aclipar3d(inflevg,0:ksmax, ks3d ))
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:ALLOCATE_ARP',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_arp
!
!
!
SUBROUTINE SET_SEED_ARP(ydarp,kseed)

TYPE (SPECTRAL_ARP), INTENT(INOUT) :: ydarp
INTEGER(KIND=JPIM), INTENT(IN) ::  kseed

INTEGER(KIND=JPIM) :: inflevg,inflevl,ispec2,ispec2g
INTEGER(KIND=JPIM) :: js, jfld, jl, il, ISMAX,is2d,is3d
INTEGER(KIND=JPIM) :: jm, im, ijsg, ijs, jnx, ilenx
INTEGER(KIND=JPIM) :: jjj
LOGICAL            :: llclip

TYPE(randomNumberStream) :: yl_seeds
REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE :: zseed

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_SEED_ARP',0,ZHOOK_HANDLE)

!
!    initial checks
!
YDARP%ISEED0=kseed
!
!   some shortcuts
!
inflevg=ydarp%sf%nflevg
inflevl=ydarp%sf%nflevl
ispec2 =ydarp%sf%nspec2
ispec2g=ydarp%sf%nspec2g
ismax  =ydarp%sf%nsmax
is2d   =ydarp%sf%ns2d
is3d   =ydarp%sf%ns3d
!
!   generate seeds (global)
!
CALL INITIALIZE_RANDOM_NUMBERS( KSEED, YL_SEEDS )
if (is2d>0) then
  ALLOCATE(ZSEED( (ismax+1)*IS2D ))
  CALL UNIFORM_DISTRIBUTION (ZSEED, YL_SEEDS)
  YDARP%ISEED2D= FLOOR(RESHAPE(ZSEED, (/(ismax+1), IS2D /) ) * (HUGE(1_JPIM)-1))
  DEALLOCATE(ZSEED)
endif
if (is3d>0) then
  ALLOCATE(ZSEED( INFLEVG*(ismax+1)*IS3D ))
  CALL UNIFORM_DISTRIBUTION (ZSEED, YL_SEEDS)
  YDARP%ISEED3D= FLOOR(RESHAPE(ZSEED, (/INFLEVG, ismax+1, IS3D /) ) * (HUGE(1_JPIM)-1))
  DEALLOCATE(ZSEED)
endif
!
!   (re-)initialise the random streams for 2D fields
!
IF (is2d>0) THEN
  DO JFLD=1, IS2D
    DO jm=1,ydarp%sf%nump
      im=myms(jm)
      CALL INITIALIZE_RANDOM_NUMBERS( ydarp%iseed2d(im,jfld), ydarp%rs2d(jm, jfld))
    ENDDO
  ENDDO
ENDIF
!
!   initialise the random streams for 3D fields
!
IF (is3d>0) THEN
  DO jfld=1, is3d
    DO jm=1,ydarp%sf%nump
      im=myms(jm)
      DO jl=1,ydarp%sf%nflevl
        il=mylevs(jl)
        CALL INITIALIZE_RANDOM_NUMBERS( ydarp%iseed3d(il,im,jfld), ydarp%rs3d(jl,jm, jfld))
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_SEED_ARP',1,ZHOOK_HANDLE)

END SUBROUTINE SET_SEED_ARP
  
!
!
!
SUBROUTINE deallocate_arp(ydarp)
! ----------------------------------------------------------------------
! deallocate components of ydarp
! ----------------------------------------------------------------------
TYPE (SPECTRAL_ARP), INTENT(INOUT) :: ydarp

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:DEALLOCATE_ARP',0,ZHOOK_HANDLE)
CALL deallocate_spec( ydarp%sf )
IF (ydarp%lsum) THEN
  CALL deallocate_spec( ydarp%sfsum )
ENDIF

IF (ASSOCIATED( YDARP%ISEED2D )) DEALLOCATE(YDARP%ISEED2D)
IF (ASSOCIATED( YDARP%ISEED3D )) DEALLOCATE(YDARP%ISEED3D)

IF (ASSOCIATED( YDARP%RS2D    )) DEALLOCATE(YDARP%RS2D)
IF (ASSOCIATED( YDARP%RS3D    )) DEALLOCATE(YDARP%RS3D)

IF (ASSOCIATED( YDARP%SDEV2D  )) DEALLOCATE(YDARP%SDEV2D)
IF (ASSOCIATED( YDARP%SDEV3D  )) DEALLOCATE(YDARP%SDEV3D)

IF (ASSOCIATED( YDARP%ACLIP2D  )) DEALLOCATE(YDARP%ACLIP2D)
IF (ASSOCIATED( YDARP%ACLIP3D  )) DEALLOCATE(YDARP%ACLIP3D)

IF (ASSOCIATED( YDARP%ACLIPAR2D  )) DEALLOCATE(YDARP%ACLIPAR2D)
IF (ASSOCIATED( YDARP%ACLIPAR3D  )) DEALLOCATE(YDARP%ACLIPAR3D)

IF (ASSOCIATED( YDARP%PHI2D   )) DEALLOCATE(YDARP%PHI2D)
IF (ASSOCIATED( YDARP%PHI3D   )) DEALLOCATE(YDARP%PHI3D)

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:DEALLOCATE_ARP',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_ARP
!
!
!
SUBROUTINE set_arp2d(ydarp,sdev2d,phi2d,spgmu,spglambda,spgsigma,sdevtot,spgq,spga_dt_max,spga_dt_min,aclip2d)
! ----------------------------------------------------------------------
! set standard deviation and correlation 
! ----------------------------------------------------------------------

TYPE (SPECTRAL_ARP), INTENT(INOUT) :: ydarp
REAL(KIND=JPRB), DIMENSION(:,:), OPTIONAL, INTENT(IN) :: sdev2d, phi2d
REAL(KIND=JPRB), OPTIONAL,  INTENT(IN) :: spgmu, spglambda, spgsigma,sdevtot,spgq
REAL(KIND=JPRB), OPTIONAL,  INTENT(IN) :: spga_dt_max,spga_dt_min
REAL(KIND=JPRB), DIMENSION(:,:),   OPTIONAL, INTENT(IN) :: aclip2d

INTEGER(KIND=JPIM) :: jn , js
REAL(KIND=JPRB)    :: zphi_fac0, zphi

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_ARP2D',0,ZHOOK_HANDLE)

if (present(sdev2d)) then
  ydarp%sdev2d=sdev2d
endif
if (present(phi2d)) then
  ydarp%phi2d =phi2d
endif

if (present(spgmu)) then
  ydarp%spgmu=spgmu
endif
if (present(spglambda)) then
  ydarp%spglambda=spglambda
endif
if (present(spgsigma)) then
  ydarp%spgsigma=spgsigma
endif
if (present(sdevtot)) then
  ydarp%sdevtot=sdevtot
endif
if (present(spgq)) then
  ydarp%spgq=spgq
endif
if (present(spga_dt_max)) then
  ydarp%spga_dt_max=spga_dt_max
endif
if (present(spga_dt_min)) then
  ydarp%spga_dt_min=spga_dt_min
endif

if (present(aclip2d)) then
  ydarp%aclip2d =aclip2d
else
  if (ydarp%lclip .and. present(sdev2d)) then
    ydarp%aclip2d=10._JPRB * ydarp%sdev2d
  endif
endif

if (ydarp%lclip .and. present(phi2d)) then
  do js=lbound(ydarp%sdev2d,dim=2), ubound(ydarp%sdev2d,dim=2)
    do jn=lbound(ydarp%sdev2d,dim=1), ubound(ydarp%sdev2d,dim=1)
      zphi=ydarp%phi2d( jn, js)
      zphi_fac0 = 1._JPRB / SQRT( 1._JPRB - zphi*zphi)
      ydarp%aclipar2d(jn,js) = zphi_fac0 * ydarp%aclip2d(jn,js)
    enddo
  enddo
endif

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_ARP2D',1,ZHOOK_HANDLE)

END SUBROUTINE set_arp2d
!
!
!
SUBROUTINE set_arp(ydarp,sdev2d,sdev3d,phi2d,phi3d,aclip2d,aclip3d)
! ----------------------------------------------------------------------
! set standard deviation and correlation 
! ----------------------------------------------------------------------

TYPE (SPECTRAL_ARP), INTENT(INOUT) :: ydarp
REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN) :: sdev2d, phi2d
REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(IN) :: sdev3d, phi3d
REAL(KIND=JPRB), DIMENSION(:,:),    OPTIONAL,INTENT(IN) :: aclip2d
REAL(KIND=JPRB), DIMENSION(:,:,:),  OPTIONAL,INTENT(IN) :: aclip3d

INTEGER(KIND=JPIM) :: jn , js, jlev
REAL(KIND=JPRB)    :: zphi_fac0, zphi

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_ARP',0,ZHOOK_HANDLE)

ydarp%sdev2d=sdev2d; ydarp%sdev3d=sdev3d
ydarp%phi2d =phi2d;  ydarp%phi3d =phi3d
if (present(aclip2d)) then
  ydarp%aclip2d=aclip2d
else
  if (ydarp%lclip) then
    ydarp%aclip2d=10._JPRB * ydarp%sdev2d
  endif
endif

if (ydarp%lclip) then
  do js=lbound(ydarp%sdev2d,dim=2), ubound(ydarp%sdev2d,dim=2)
    do jn=lbound(ydarp%sdev2d,dim=1), ubound(ydarp%sdev2d,dim=1)
      zphi=ydarp%phi2d( jn, js)
      zphi_fac0 = 1._JPRB / SQRT( 1._JPRB - zphi*zphi)
      ydarp%aclipar2d(jn,js) = zphi_fac0 * ydarp%aclip2d(jn,js)
    enddo
  enddo
endif

if (present(aclip3d)) then
  ydarp%aclip3d=aclip3d
else
  if (ydarp%lclip) then
    ydarp%aclip3d=10._JPRB * ydarp%sdev3d
  endif
endif

if (ydarp%lclip) then
  do js=lbound(ydarp%sdev3d,dim=3), ubound(ydarp%sdev3d,dim=3)
    do jn=lbound(ydarp%sdev3d,dim=2), ubound(ydarp%sdev3d,dim=2)
      do jlev=lbound(ydarp%sdev3d,dim=1), ubound(ydarp%sdev3d,dim=1)
        zphi=ydarp%phi3d(jlev, jn, js)
        zphi_fac0 = 1._JPRB / SQRT( 1._JPRB - zphi*zphi)
        ydarp%aclipar3d(jlev,jn,js) = zphi_fac0 * ydarp%aclip3d(jlev,jn,js)
      enddo
    enddo
  enddo
endif

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SET_ARP',1,ZHOOK_HANDLE)

END SUBROUTINE set_arp
!
!
!
SUBROUTINE evolve_arp(ydarp,karp,ldinit)
! ----------------------------------------------------------------------
! evolve the autoregressive process by karp steps
! ----------------------------------------------------------------------
TYPE (SPECTRAL_ARP),          INTENT(INOUT) :: ydarp
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: karp
LOGICAL, OPTIONAL,            INTENT(IN)    :: ldinit
!
!   local variables
!
LOGICAL :: llinit
INTEGER(KIND=JPIM) :: isteps,jstep
INTEGER(KIND=JPIM) :: jmloc, im,jir,jn, inm, ilen1, ilen2, idxnar, irmax, inmax, inn
INTEGER(KIND=JPIM) :: jlev,jfld,ilev
REAL(KIND=JPRB)    :: znoise, zphi, zphi_fac0, zlimit
REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: znar2d
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: znar3d
!
#include "fkstar.func.h"
#include "abor1.intfb.h"
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:EVOLVE_ARP',0,ZHOOK_HANDLE)
IF (PRESENT(ldinit)) THEN
  llinit=ldinit
ELSE
  llinit=.FALSE.
ENDIF
IF (PRESENT(karp)) THEN
  isteps=karp
ELSE
  isteps=1
ENDIF

IF (LELAM) THEN
  ALLOCATE(znar2d(                 ydarp%sf%ns2d,4*(1+ydarp%sf%nsmax)))
  ALLOCATE(znar3d(ydarp%sf%nflevl, ydarp%sf%ns3d,4*(1+ydarp%sf%nsmax)))
ELSE
  ALLOCATE(znar2d(                 ydarp%sf%ns2d,2*(1+ydarp%sf%nsmax)))
  ALLOCATE(znar3d(ydarp%sf%nflevl, ydarp%sf%ns3d,2*(1+ydarp%sf%nsmax)))
ENDIF

DO jstep=1, isteps
  !
  !   generate new noise and add to spectral field
  !
  DO jmloc=1,ydarp%sf%nump
    im=myms(jmloc)
    !
    !   generate all random numbers for M=IM and N=M, M+1, ..., NSMAX
    !    real and imaginary part (factor min(1,im))
    !
    !   To avoid code duplication, the innermost part of the loop is shareed by global and lam models,
    !   only the spectral indexing changes: [FBt]
    !                       in global                    in lam
    !      jir:          scans 1 or 2 coeffs       scans 4 coeffs: sinx,cosx,siny,cosy
    !      n-index:      goes from m to nsmax      goes from 0 to the spectral m-truncation f(n) i.e. the ellipse width
    !      totalwavenum: is n                      is fkstar(n,m) as in Jb
    !
    IF (LELAM) THEN
      ilen2=ydarp%sf%ncpl4m(im) ! number of real and imaginary coefficients for M=im
    ELSE
      ilen1=ydarp%sf%nsmax-im+1 ! number of N wavenumbers for M=im
      ilen2=(1+MIN(1,im))*ilen1 ! number of real and imaginary coefficients for M=im
    ENDIF
    DO jfld=1,ydarp%sf%ns2d
      CALL GAUSSIAN_DISTRIBUTION(  znar2d(jfld,     1:ilen2), ydarp%rs2d(jmloc,     jfld) )
    ENDDO
    DO jfld=1,ydarp%sf%ns3d
      DO jlev=1,ydarp%sf%nflevl
        CALL GAUSSIAN_DISTRIBUTION(znar3d(jlev,jfld,1:ilen2), ydarp%rs3d(jlev,jmloc,jfld) )
      ENDDO
    ENDDO
    if(lelam)then
      irmax=3                  ! lam : 4 spectral coeffs per (n,m)
    else
      irmax=min(1,im)          ! global: 1 or 2 spectral coeffs per (n,m)
    endif
    DO jir=0,irmax
      if(lelam)then
        inmax=ydarp%sf%ncpl4m(im)/4 - 1  ! lam : ncpl4(m)/4 complex coeffs for each m
      else
        inmax=ydarp%sf%nsmax-im          ! global: nsmax-m+1 complex coeffs for each m
      endif
      DO jn=0,inmax
        if(lelam) then
          inn=FKSTAR(jn,im,ydarp%sf%nsmax,ydarp%sf%nmsmax)   ! lam : total wavenumber=f(n,m)
          inm=ydarp%sf%nesm0(im)+jn*4+jir
          idxnar=1+jn*4+jir
        else
          inn=jn+im                                          ! global: total wavenumber
          inm=ydarp%sf%nasm0(im)+jn*2+jir
          idxnar=1+jn*(1+MIN(1,im))+jir
        endif
        !
        !   2D fields
        !
        DO jfld=1,ydarp%sf%ns2d

          znoise = ydarp%sdev2d( inn, jfld ) * znar2d(jfld, idxnar)
          !
          !   clipping of forcing noise
          !
          IF (ydarp%lclip) THEN
            zlimit=ydarp%aclip2d( inn, jfld )
            znoise=MAX(-zlimit,MIN(zlimit, znoise))
          ENDIF
          zphi   = ydarp%phi2d(  inn, jfld )
          IF (llinit) THEN
            zphi_fac0 = 1._JPRB / SQRT( 1._JPRB - zphi*zphi) ! stdev ratio between AR(1) and
            !    forcing noise
            znoise = znoise * zphi_fac0
          ENDIF
          ydarp%sf%sp2d( inm, jfld ) = zphi * ydarp%sf%sp2d( inm, jfld ) + znoise
          !
          !   clipping of AR(1)
          !
          IF (ydarp%lclip) THEN
            zlimit=ydarp%aclipar2d( inn, jfld )
            ydarp%sf%sp2d( inm, jfld ) = MAX(-zlimit, MIN(zlimit,ydarp%sf%sp2d( inm, jfld )))
          ENDIF
        ENDDO
        !
        !   3D fields
        !
        DO jfld=1,ydarp%sf%ns3d
          DO jlev=1,ydarp%sf%nflevl
            ilev=mylevs(jlev)
            znoise = ydarp%sdev3d( ilev, inn, jfld ) * znar3d(jlev,jfld,idxnar)
            !
            !   clipping of forcing noise
            !
            IF (ydarp%lclip) THEN
              zlimit=ydarp%aclip3d( ilev, inn, jfld )
              znoise=MAX(-zlimit,MIN(zlimit, znoise))
            ENDIF
            zphi   = ydarp%phi3d(  ilev, inn, jfld )
            IF (llinit) THEN
              zphi_fac0 = 1._JPRB / SQRT( 1._JPRB - zphi*zphi) ! stdev ratio between AR(1) and
                                                               !    forcing noise
              znoise = znoise * zphi_fac0
            ENDIF
            ydarp%sf%sp3d( jlev, inm, jfld ) = zphi * ydarp%sf%sp3d( jlev, inm, jfld ) + znoise
            !
            !   clipping of AR(1)
            !
            IF (ydarp%lclip) THEN
              zlimit=ydarp%aclipar3d( ilev, inn, jfld )
              ydarp%sf%sp3d( jlev, inm, jfld ) = MAX(-zlimit, MIN(zlimit,ydarp%sf%sp3d( jlev, inm, jfld )))
            ENDIF
          ENDDO ! JLEV
        ENDDO ! JFLD
      ENDDO ! JN
    ENDDO ! JIR
  ENDDO ! JMLOC
ENDDO ! JSTEP

DEALLOCATE(ZNAR2D)
DEALLOCATE(ZNAR3D)

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:EVOLVE_ARP',1,ZHOOK_HANDLE)
end SUBROUTINE evolve_arp
!
!
!
SUBROUTINE evolve_arp_spg(ydarp,ydarpp1,ydarpp2,ydarpp3,karp,ldinit)
! ----------------------------------------------------------------------
! evolve the SPG field by nsubteps
! ----------------------------------------------------------------------
TYPE (SPECTRAL_ARP),          INTENT(INOUT) :: ydarp
TYPE (SPECTRAL_ARP),OPTIONAL, INTENT(INOUT) :: ydarpp1,ydarpp2,ydarpp3
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: karp
LOGICAL, OPTIONAL,            INTENT(IN)    :: ldinit
!
!   local variables
!
LOGICAL :: llinit
INTEGER(KIND=JPIM) :: isteps,jstep,i
INTEGER(KIND=JPIM) :: jmloc, im,jir,jn, inm, ilen1, ilen2, idxnar, irmax, inmax, inn
INTEGER(KIND=JPIM) :: jfld
INTEGER(KIND=JPIM) :: maxsubsteps 
REAL(KIND=JPRB)    :: zlimit
REAL(KIND=JPRB)    :: spgnumber, spgprev1, spgprev2, spgprev3
REAL(KIND=JPRB)    :: spgrep, spgren, spgimp, spgimn, spggamma
REAL(KIND=JPRB), DIMENSION(:),     ALLOCATABLE :: znoise
REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: znar2d
!
#include "fkstar.func.h"
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:EVOLVE_ARP_SPG',0,ZHOOK_HANDLE)
IF (PRESENT(ldinit)) THEN
  llinit=ldinit
ELSE
  llinit=.FALSE.
ENDIF
IF (PRESENT(karp)) THEN
  isteps=karp
ELSE
  isteps=1
ENDIF

maxsubsteps=8  ! There should be better defined in the future
ALLOCATE(znoise(maxsubsteps))
ALLOCATE(znar2d(                 ydarp%sf%ns2d,4*(1+ydarp%sf%nsmax)*maxsubsteps))

DO jstep=1, isteps
  !
  !   generate new noise and add to spectral field
  !
  DO jmloc=1,ydarp%sf%nump
    im=myms(jmloc)
    !
    !   generate all random numbers for M=IM and N=M, M+1, ..., NSMAX
    !    real and imaginary part (factor min(1,im))
    !
    !   To avoid code duplication, the innermost part of the loop is shareed by global and lam models,
    !   only the spectral indexing changes: [FBt]
    !                       in global                    in lam
    !      jir:          scans 1 or 2 coeffs       scans 4 coeffs: sinx,cosx,siny,cosy
    !      n-index:      goes from m to nsmax      goes from 0 to the spectral m-truncation f(n) i.e. the ellipse width
    !      totalwavenum: is n                      is fkstar(n,m) as in Jb
    !
    ilen2=ydarp%sf%ncpl4m(im) ! number of real and imaginary coefficients for M=im
    DO jfld=1,ydarp%sf%ns2d
      CALL GAUSSIAN_DISTRIBUTION(  znar2d(jfld,     1:ilen2*maxsubsteps), ydarp%rs2d(jmloc,     jfld) )
    ENDDO
    irmax=3                  ! lam : 4 spectral coeffs per (n,m)
    DO jir=0,irmax
      inmax=ydarp%sf%ncpl4m(im)/4 - 1  ! lam : ncpl4(m)/4 complex coeffs for each m
      DO jn=0,inmax
        inn=FKSTAR(jn,im,ydarp%sf%nsmax,ydarp%sf%nmsmax)   ! lam : total wavenumber=f(n,m)
        inm=ydarp%sf%nesm0(im)+jn*4+jir
        idxnar=1+jn*4+jir
        !
        !   2D fields
        !
        DO jfld=1,ydarp%sf%ns2d
          !
          !   clipping of forcing noise
          !
          IF (ydarp%lclip) THEN
              IF (llinit) THEN
                zlimit=4.0_JPRB
              ELSE
                zlimit=10.0_JPRB
              ENDIF
            do i=1,maxsubsteps
              znoise(i)=znar2d(jfld,(idxnar-1)*maxsubsteps+i)
              znoise(i)=MAX(-zlimit,MIN(zlimit, znoise(i)))
              znoise(i)=ydarp%sdevtot*znoise(i)
            enddo
          ENDIF
          spgprev1=ydarpp1%sf%sp2d( inm, jfld )
          spgprev2=ydarpp2%sf%sp2d( inm, jfld )
          spgprev3=ydarpp3%sf%sp2d( inm, jfld )
          CALL SPGSOLVER (llinit,jn,im,jir,inn,ydarp%sf%nsmax,ydarp%sf%nmsmax,maxsubsteps,&
               &  ydarp%spgq,ydarp%spgsigma,ydarp%spglambda,&
               &  ydarp%spgmu,ydarp%spga_dt_max,ydarp%spga_dt_min,znoise(1:maxsubsteps),&
               &  spgprev1,spgprev2,spgprev3)            
              ydarpp1%sf%sp2d( inm, jfld ) = spgprev1
              ydarpp2%sf%sp2d( inm, jfld ) = spgprev2
              ydarpp3%sf%sp2d( inm, jfld ) = spgprev3
        ENDDO
      ENDDO ! JN
    ENDDO ! JIR
    DO jir=0,irmax
      inmax=ydarp%sf%ncpl4m(im)/4 - 1  ! lam : ncpl4(m)/4 complex coeffs for each m
      DO jn=0,inmax
        inn=FKSTAR(jn,im,ydarp%sf%nsmax,ydarp%sf%nmsmax)   ! lam : total wavenumber=f(n,m)
        inm=ydarp%sf%nesm0(im)+jn*4+jir
        idxnar=1+jn*4+jir
        DO jfld=1,ydarp%sf%ns2d
          spgrep=ydarpp1%sf%sp2d( ydarp%sf%nesm0(im)+jn*4  , jfld)
          spgren=ydarpp1%sf%sp2d( ydarp%sf%nesm0(im)+jn*4+1, jfld)
          spgimp=ydarpp1%sf%sp2d( ydarp%sf%nesm0(im)+jn*4+2, jfld)
          spgimn=ydarpp1%sf%sp2d( ydarp%sf%nesm0(im)+jn*4+3, jfld)
          CALL SPGTRANS (jn,im,jir,inn,ydarp%sf%nsmax,ydarp%sf%nmsmax,&
             & ydarp%spgq,ydarp%spglambda,ydarp%spgmu,ydarp%spga_dt_max,ydarp%spga_dt_min, &
             & spgnumber,spgrep,spgren,spgimp,spgimn)
          ydarp%sf%sp2d( inm, jfld ) = spgnumber
        ENDDO
      ENDDO
    ENDDO
  ENDDO ! JMLOC
ENDDO ! JSTEP

DEALLOCATE(ZNAR2D)

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:EVOLVE_ARP_SPG',1,ZHOOK_HANDLE)
end SUBROUTINE evolve_arp_spg
!
!
!
SUBROUTINE sum_arps(ydarp)
! ----------------------------------------------------------------------
! sum autoregressive processes
! ----------------------------------------------------------------------
TYPE (SPECTRAL_ARP),          INTENT(INOUT) :: ydarp
!
!   local variables
!
INTEGER(KIND=JPIM) :: jmloc, im,jir,jn, inm
INTEGER(KIND=JPIM) :: js,jl,jf,ispec2,iflevl

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SUM_ARPS',0,ZHOOK_HANDLE)

IF (.NOT.ydarp%lsum) THEN
  CALL abor1('ydarp%lsum has to be true in order to use sum_arps.')
ENDIF

ispec2=ydarp%sf%nspec2
iflevl=ydarp%sf%NFLEVL

if (ydarp%sf%ns2d > 0) then
  ydarp%sfsum%sp2d(1:ispec2,1)=ydarp%sf%sp2d(1:ispec2,1)
endif

!yt!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jf,js)
DO jf=2,ydarp%sf%NS2D
  DO js=1,ispec2
    ydarp%sfsum%sp2d(js,1) = ydarp%sfsum%sp2d(js,1) + ydarp%sf%sp2d(js,jf)
  ENDDO
ENDDO
!yt!$OMP END PARALLEL DO

if (ydarp%sf%ns3d > 0) then
  ydarp%sfsum%sp3d(1:iflevl,1:ispec2,1)=ydarp%sf%sp3d(1:iflevl,1:ispec2,1)
endif
!yt!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jf,js,jl)
DO jf=2,ydarp%sf%ns3d
  DO js=1,ispec2
    DO jl=1,iflevl
      ydarp%sfsum%sp3d(jl,js,1) = ydarp%sfsum%sp3d(jl,js,1) + ydarp%sf%sp3d(jl,js,jf)
    ENDDO
  ENDDO
ENDDO
!yt!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('SPECTRAL_ARP_MOD:SUM_ARPS',1,ZHOOK_HANDLE)

end SUBROUTINE sum_arps
!
!
!
SUBROUTINE spgsolver (llinit,jn,im,jir,inn,spgnmax,spgmmax,maxsubsteps,q,sigma,lambda,mu,a_dt_max,a_dt_min,randnum,p1,p2,p3)
LOGICAL, OPTIONAL          , INTENT(IN)   :: llinit
INTEGER(KIND=JPIM)         , INTENT(IN)   :: jn, im, jir, inn   ! 3-dimensional index
INTEGER(KIND=JPIM)         , INTENT(IN)   :: spgnmax,spgmmax,maxsubsteps
REAL(KIND=JPRB)            , INTENT(IN)   :: q                  ! smoothness
REAL(KIND=JPRB)            , INTENT(IN)   :: sigma              ! standart deviation
REAL(KIND=JPRB)            , INTENT(IN)   :: lambda, mu         ! spatio and temporal pseudoscales
REAL(KIND=JPRB)            , INTENT(IN)   :: a_dt_max,a_dt_min
REAL(KIND=JPRB)            , INTENT(INOUT)   :: randnum(:)
REAL(KIND=JPRB)            , INTENT(INOUT)  :: p1,p2,p3         ! Actual part of random process in previous timesteps

Real(KIND=JPRB), Allocatable    :: xi_nml(:)
Integer(KIND=JPIM) :: nsubsteps,i         ! number of steps between two answers
REAL(KIND=JPRB)    :: a_dt_curr,maxwn,currwn
REAL(KIND=JPRB)    :: spggamma
Real(KIND=JPRB)    :: delta_t           ! delta_t = timeslice / nsubsteps
Real(KIND=JPRB)    :: a_nml             ! a_nml = P_dn(n,m,l,...)
Real(KIND=JPRB)    :: b_nml             ! Var(xi_mnl)
Real(KIND=JPRB)    :: discr_corr        ! we multiply our field by this factor because the variance in continious case
                             ! is different from variance of the field, obtained from our discrete integration scheme
Real(KIND=JPRB)    :: alpha
!Real :: xi_first(1:3*nsample)     ! Since our differential equation has order three, we should define
                                  ! three initial steps to start the integration
Real(KIND=JPRB) :: kappa                     ! parameter of the inegrated equation (1+a_nml*dt)
Real(KIND=JPRB) :: c1, c2             ! correlation for 1 step and for 2 steps of integration

spggamma=real(spgmmax)/real(spgnmax)
maxwn=sqrt((real(spgmmax))**2+(real(spgnmax))**2)
currwn=sqrt((spggamma*real(jn))**2+real(im)**2)
a_dt_curr=a_dt_min+(currwn/maxwn)**2*(a_dt_max-a_dt_min)
a_nml = mu * ((1. + ((spggamma*real(jn))**2+real(im)**2) * lambda**2)**q)

If (TDT/4 < a_dt_curr/ a_nml) Then
  nsubsteps = 4
Else
  nsubsteps = 1 + NINT(TDT / (a_dt_curr/ a_nml))
End If

delta_t = TDT / (nsubsteps * 1.)

IF (nsubsteps.gt.maxsubsteps) THEN
  CALL ABOR1('    TOO BIG NSUBSTEPS')
ENDIF

Allocate(xi_nml(1:(nsubsteps+3)))

discr_corr=sqrt(1. + 0.5 * a_nml * delta_t)**5/Sqrt((a_nml * delta_t)**4*1./6.+&
         & (a_nml * delta_t)**3*2./3.+(a_nml * delta_t)**2*5./3.+(a_nml * delta_t)*2.+1)

Call CALC_CORR(a_nml, delta_t, c1)
Call CALC_CORR(a_nml, 2*delta_t, c2)

kappa=1+a_nml*delta_t
IF (llinit) THEN
  xi_nml(1)=randnum(1)
  xi_nml(2)=c1*randnum(1)+Sqrt(1-c1**2)*randnum(2)
  xi_nml(3)=c2*randnum(1)+((c1*(1-c2))/Sqrt(1-c1**2))*randnum(2)+&
           & Sqrt(1-c2**2-((c1*(1-c2))/Sqrt(1-c1**2))**2)*randnum(3)
  If ((jir==0).or.(jir==1)) then
    If ((jn .ne. 0) .OR. (im .ne. 0)) Then
      xi_nml(1:3)=xi_nml(1:3)*sigma*Sqrt(3./(16.*a_nml**5))* (1. / sqrt(2.))
    Else
      xi_nml(1:3)=xi_nml(1:3) * ( sigma / sqrt((16./3.)*a_nml**5) )
    End If
  Else
    xi_nml(1:3)=xi_nml(1:3)*sigma*Sqrt(3./(16.*a_nml**5))* (1. / sqrt(2.)) 
  End if
ELSE
  xi_nml(1)=p3
  xi_nml(2)=p2
  xi_nml(3)=p1
ENDIF

DO i=4,nsubsteps+3
  alpha=randnum(i)
  If ((jir==0).or.(jir==1)) then
    If (jn==0 .and. im==0) Then
      alpha = alpha * sqrt(delta_t)
    Else
      alpha = alpha * sqrt(delta_t) / SQRT(2.0)
    End If
  Else
    alpha = alpha * sqrt(delta_t) / Sqrt(2.)
  End if
  xi_nml(i) = (3*kappa**2*xi_nml(i-1)-3*kappa*xi_nml(i-2)+xi_nml(i-3)+sigma*delta_t**2*alpha)/(kappa**3)
ENDDO
If ((jir==2).or.(jir==3)) then
  IF( (jn==0) .and. (im==0) ) THEN
    xi_nml(:) = 0.0
  ENDIF
End if
p1=xi_nml(nsubsteps+3)
p2=xi_nml(nsubsteps+2)
p3=xi_nml(nsubsteps+1)

Deallocate (xi_nml)

end SUBROUTINE spgsolver
!
!
!
SUBROUTINE spgtrans (jn,im,jir,inn,spgnmax,spgmmax,q,lambda,mu,a_dt_max,a_dt_min,a1,rep,ren,imp,imn)
INTEGER(KIND=JPIM)         , INTENT(IN)   :: jn, im, jir, inn   ! 3-dimensional index
INTEGER(KIND=JPIM)         , INTENT(IN)   :: spgnmax,spgmmax
REAL(KIND=JPRB)            , INTENT(IN)   :: q                  ! smoothness
REAL(KIND=JPRB)            , INTENT(IN)   :: lambda, mu         ! spatio and temporal pseudoscales
REAL(KIND=JPRB)            , INTENT(IN)   :: a_dt_max,a_dt_min
REAL(KIND=JPRB)            , INTENT(OUT)  :: a1                 ! Actual part of random process xi_nml
REAL(KIND=JPRB)            , INTENT(IN)   :: rep,ren,imp,imn    ! Actual part of random process in previous timesteps

Integer(KIND=JPIM) :: nsubsteps,i       ! number of steps between two answers
REAL(KIND=JPRB)    :: a_dt_curr,maxwn,currwn
REAL(KIND=JPRB)    :: spggamma
Real(KIND=JPRB)    :: delta_t           ! delta_t = timeslice / nsubsteps
Real(KIND=JPRB)    :: a_nml             ! a_nml = P_dn(n,m,l,...)
Real(KIND=JPRB)    :: discr_corr        ! we multiply our field by this factor because the variance in continious case
                             ! is different from variance of the field, obtained from our discrete integration scheme

if (jir==0) then
  if (im==0.or.jn==0) then
    a1=rep
  else
    a1=(rep+ren)/2.0
  endif
endif

if (jir==3) then
  if (im==0.or.jn==0) then
    a1=rep
  else
    a1=(rep-ren)/2.0
  endif
endif

if (jir==1) then
  if (im==0.or.jn==0) then
    a1=-imp
  else
    a1=(-imp-imn)/2.0
  endif
endif

if (jir==2) then
  if (im==0.or.jn==0) then
    a1=-imp
  else
    a1=(-imp+imn)/2.0
  endif
endif

spggamma=real(spgmmax)/real(spgnmax)
maxwn=sqrt((real(spgmmax))**2+(real(spgnmax))**2)
currwn=sqrt((spggamma*real(jn))**2+real(im)**2)
a_dt_curr=a_dt_min+(currwn/maxwn)**2*(a_dt_max-a_dt_min)
a_nml = mu * ((1. + ((spggamma*real(jn))**2+real(im)**2) * lambda**2)**q)

If (TDT/4 < a_dt_curr/ a_nml) Then
  nsubsteps = 4
Else
  nsubsteps = 1 + NINT(TDT / (a_dt_curr/ a_nml))
End If

delta_t = TDT / (nsubsteps * 1.)

discr_corr=sqrt(1. + 0.5 * a_nml * delta_t)**5/Sqrt((a_nml * delta_t)**4*1./6.+&
         & (a_nml * delta_t)**3*2./3.+(a_nml * delta_t)**2*5./3.+(a_nml * delta_t)*2.+1)

a1=a1*discr_corr
a1=a1/((2*RPI)**2)

end subroutine spgtrans
!
!
!
Subroutine CALC_CORR(a_mnl, time, corr)

!*********************************************************************************************************
! PURPOSE
!
! We calculate the temporal correlation in spectral space by explicit assymptotic formula
!
! Author: D Gayfulin, 2013
! Current code owner: D. Gayfulin
! Last update: December, 2013

Real(KIND=JPRB), intent(in) :: a_mnl
Real(KIND=JPRB), intent(in) :: time
Real(KIND=JPRB), intent(out):: corr

!===========Exexcution==========================
corr=(exp(-a_mnl*time))*(1+a_mnl*time+(1./3.)*(a_mnl*time)**2)

End Subroutine CALC_CORR

! ------------------------------------------------------------------

END MODULE SPECTRAL_ARP_MOD
