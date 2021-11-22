MODULE glspectral

#ifdef ALADIN

 !
 ! Spectral transforms for usage when en/decoding ALADIN FA files
 ! Contains four subroutines :setup_spectral,gps,spg,espareord
 ! 
 ! This requiers the tal/tfl/lfi libraries
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry
 USE yomgstats,        ONLY : lbarrier_stats
 USE konstants,        ONLY : pi
#ifdef WITH_FFTW
 USE tpm_fftw,         ONLY : fftw_resol
#endif

 IMPLICIT NONE

 SAVE

 INTEGER(KIND=JPIM) :: dimx,dimy,truncx,truncy,ngptot,nspec,ndgux
 INTEGER(KIND=JPIM), ALLOCATABLE :: ispecini(:),ispecfin(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: fspecini(:),fspecfin(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: ndim0g(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: INSNAX(:),INSMAX(:)

 REAL(KIND=JPRB), ALLOCATABLE :: sp_oro(:)

 LOGICAL :: do_spectral = .TRUE.

 ! CGG introduce scaling for FFT (controlled by scale_spectral)
 LOGICAL :: scale_spectral = .FALSE. 

 CONTAINS

! -------------------------------------------------
! -------------------------------------------------
! -------------------------------------------------
SUBROUTINE clear_spectral

 !
 ! Clear spectral arrays
 !

 IMPLICIT NONE

#include "etrans_end.h"

#ifdef WITH_FFTW
 IF ( .NOT. ALLOCATED(FFTW_RESOL) ) &
 ALLOCATE(FFTW_RESOL(1))
#endif

 CALL etrans_end

 IF ( ALLOCATED(ispecini) ) DEALLOCATE(ispecini)
 IF ( ALLOCATED(ispecfin) ) DEALLOCATE(ispecfin)
 IF ( ALLOCATED(fspecini) ) DEALLOCATE(fspecini)
 IF ( ALLOCATED(fspecfin) ) DEALLOCATE(fspecfin)
 IF ( ALLOCATED(ndim0g  ) ) DEALLOCATE(ndim0g  )
 IF ( ALLOCATED(insnax  ) ) DEALLOCATE(insnax  )
 IF ( ALLOCATED(insmax  ) ) DEALLOCATE(insmax  )
 IF ( ALLOCATED(sp_oro  ) ) DEALLOCATE(sp_oro  )

 do_spectral = .TRUE.
 scale_spectral = .FALSE.

 RETURN

END SUBROUTINE clear_spectral
! -------------------------------------------------
! -------------------------------------------------
! -------------------------------------------------
SUBROUTINE setup_spectral(geo)

 !
 ! Setup spectral transforms
 !

 IMPLICIT NONE

#include "setup_trans0.h"
#include "esetup_trans.h"
#include "etrans_inq.h"

 ! Input

 TYPE(geometry), INTENT(IN) :: geo

 ! Local
 INTEGER(KIND=JPIM) ,ALLOCATABLE :: kloen(:),kesm0(:)
 REAL(KIND=jprb) :: z_exwn=1._jprb,z_eywn=1._jprb

 !--------------------------------------------

 ! Turn of MPI BARRIER monitoring

 lbarrier_stats = .FALSE.

 !
 ! Copy data to get the right kind
 !
 truncx = geo%truncx
 truncy = geo%truncy
 dimx = GEO%NLON
 dimy = GEO%NLAT
 ndgux = dimy

 ALLOCATE(insnax(0:truncx))
 ALLOCATE(insmax(0:truncy))
 CALL ELLIPS(truncy,truncx,INSNAX,INSMAX)

 call setup_trans0(ldmpoff=.TRUE.)

 !
 ! Define grid shape
 !

 ! required for derivatives ...
 if ( scale_spectral ) then
   z_exwn=2.0_jprb*pi/(dimx*geo%dlon)
   z_eywn=2.0_jprb*pi/(dimy*geo%dlat)
 endif

 ALLOCATE(kloen(dimy))
 kloen = dimx
 call esetup_trans(kmsmax=truncx,ksmax=truncy,kdgux=ndgux,kdgl=dimy,&
   &kloen=kloen,pexwn=z_exwn,peywn=z_eywn)

 !
 ! Load spectral array index table
 !

 ALLOCATE(   kesm0(0:truncx))
 ALLOCATE(ispecini(0:truncx))
 ALLOCATE(ispecfin(0:truncx))
 ALLOCATE(  ndim0g(0:truncx))

 call etrans_inq(kgptot=ngptot,kspec=nspec,kesm0=kesm0,kdim0g=ndim0g)

 ispecini(:)          = kesm0(:)
 ispecfin(0:truncx-1) = kesm0(1:truncx)-1
 ispecfin(truncx)     = nspec

 do_spectral = .FALSE.

 ! Deallocate
 DEALLOCATE(kloen)
 DEALLOCATE(kesm0)

 RETURN

END SUBROUTINE setup_spectral
! -------------------------------------------------
! -------------------------------------------------
! -------------------------------------------------
! -------------------------------------------------
SUBROUTINE gps(p1d,ksp,p2d,kx,ky)

 !
 ! Gridpoint to spectral transformation
 !

 IMPLICIT NONE


#include "edir_trans.h"

 INTEGER(KIND=jpim), INTENT(INOUT) :: kx,ky,ksp
 REAL(KIND=jprb), INTENT(INOUT) :: p1d(ksp),p2d(kx,ky) 

 ! Local

 INTEGER(KIND=JPIM) :: jj

 REAL(KIND=JPRB),ALLOCATABLE :: zspbuf(:,:),zgpbuf(:,:,:)

 !------------------------------------------------------

 IF ( kx /= dimx .OR. ky /= dimy .OR. ksp < nspec) THEN
    WRITE(6,*)'Your field does not match the expected size'
    WRITE(6,*)'Input kx,ky,ksp:  ',kx,ky,ksp
    WRITE(6,*)'Setup nx,ny,nspec:',dimx,dimy,nspec
    CALL abort
 ENDIF

 ALLOCATE(zgpbuf(ngptot,1,1),zspbuf(1,nspec))

 DO jj=1,dimy
  zgpbuf(dimx*(jj-1)+1:dimx*(jj-1)+dimx,1,1)=p2d(:,jj)
 ENDDO

 zspbuf=0._jprb
 p1d=0._jprb
 CALL edir_trans(pspscalar=zspbuf,pgp=zgpbuf)
 p1d(1:nspec) = zspbuf(1,1:nspec)

 DEALLOCATE(zgpbuf,zspbuf)

RETURN

END SUBROUTINE gps
!-------------------------------------------------
!-------------------------------------------------
!-------------------------------------------------
SUBROUTINE spg(p1d,ksp,p2d,kx,ky)

 !
 ! Spectral to gridpoint transformation
 !

 IMPLICIT NONE

#include "einv_trans.h"

 INTEGER(KIND=jpim), INTENT(INOUT) :: kx,ky,ksp
 REAL(KIND=jprb), INTENT(INOUT) :: p1d(ksp),p2d(kx,ky) 

 ! Local

 INTEGER(KIND=JPIM) :: jj

 REAL(KIND=JPRB),ALLOCATABLE,SAVE :: zspbuf(:,:),zgpbuf(:,:,:)

 !------------------------------------------------------

 IF ( kx /= dimx .OR. ky /= dimy .OR. ksp < nspec ) THEN
    WRITE(6,*)'Your field does not match the expected size'
    WRITE(6,*)'Input kx,ky,ksp:  ',kx,ky,ksp
    WRITE(6,*)'Setup nx,ny,nspec:',dimx,dimy,nspec
    CALL abort
 ENDIF

 ALLOCATE(zspbuf(1,nspec),zgpbuf(ngptot,1,1))

 zspbuf(1,1:nspec)=p1d(1:nspec)
 CALL einv_trans(pspscalar=zspbuf,pgp=zgpbuf)

 ! Load gridpoint array, one row per latitude row

 DO jj=1,dimy
  p2d(:,jj)=zgpbuf(dimx*(jj-1)+1:dimx*jj,1,1)
 ENDDO

 DEALLOCATE(zspbuf,zgpbuf)

 RETURN

END SUBROUTINE spg
!-------------------------------------------------
!-------------------------------------------------
!-------------------------------------------------
SUBROUTINE ESPAREORD(KFLEV,NSPEC,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)

!     Author.
!     -------
!        Lars Isaksen *ECMWF*
!
!


IMPLICIT NONE

! NSEFRE : number of degrees of freedom in the spectral space
! NSPECG : number of complex spectral coefficients (global)
! NSPEC2G = 2*NSPECG
! NDIM0G    : Defines partitioning of global spectral fields among PEs 

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV,NSPEC
REAL(KIND=jprb)   ,INTENT(INOUT) :: PSPFILE(KFLEV,NSPEC) 
REAL(KIND=jprb)   ,INTENT(INOUT) ::  PSPBUF(KFLEV,NSPEC) 
LOGICAL           ,INTENT(IN)    :: LD_FILE_TO_MODEL 

!!OV: module variables: INTEGER(KIND=JPIM) :: INSNAX(0:truncx),INSMAX(0:truncy)

INTEGER(KIND=JPIM) :: II, ISP, JLEV, JM, JN


!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

!!OV: done in setup: CALL ELLIPS(truncy,truncx,INSNAX,INSMAX)


DO JLEV=1,KFLEV
  II=0
  DO JN=0,truncy
    IF (LD_FILE_TO_MODEL) THEN
      DO JM=0,INSMAX(JN)
        ISP=ndim0g(jm)+4*JN
        II=II+4
        PSPBUF(JLEV,ISP:ISP+3)=PSPFILE(JLEV,II-3:II)
      ENDDO
    ELSE
      DO JM=0,INSMAX(JN)
        ISP=ndim0g(jm)+4*JN
        II=II+4
        PSPFILE(JLEV,II-3:II)=PSPBUF(JLEV,ISP:ISP+3)
      ENDDO
    ENDIF
  ENDDO
ENDDO

END SUBROUTINE ESPAREORD
!-------------------------------------------------
!-------------------------------------------------
!-------------------------------------------------
SUBROUTINE reorder_spectral

 !
 ! Change order of the spectral coefficients when writing to file
 ! 

 IMPLICIT NONE

 ! Local

 INTEGER(KIND=jpim) :: jm,jn,ii

 IF (ALLOCATED(fspecini)) DEALLOCATE(fspecini)
 IF (ALLOCATED(fspecfin)) DEALLOCATE(fspecfin)
 ALLOCATE(fspecini(0:truncy))
 ALLOCATE(fspecfin(0:truncy))


 II=0
 DO JN=0,truncy
      DO JM=0,INSMAX(JN)
        II=II+4
      ENDDO
      fspecfin(jn) = ii
 ENDDO
 fspecini(0) = 1
 fspecini(1:truncy) = fspecfin(0:truncy-1) + 1

END SUBROUTINE reorder_spectral
!-------------------------------------------------
!-------------------------------------------------
!-------------------------------------------------

#endif

END MODULE glspectral
