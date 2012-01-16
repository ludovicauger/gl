MODULE spectral

#ifdef ALADIN

 !
 ! Spectral transforms for usage when en/decoding ALADIN FA files
 ! Contains four subroutines :setup_spectral,gps,spg,espareord
 ! 
 ! This requiers the tal/tfl/lfi libraries
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,     ONLY : geometry
 USE yomgstats, ONLY : lbarrier_stats


 IMPLICIT NONE

 SAVE

 INTEGER(KIND=JPIM) :: dimx,dimy,exty,truncx,truncy,ngptot,nspec,ndgux
 INTEGER(KIND=JPIM), ALLOCATABLE :: ispecini(:),ispecfin(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: fspecini(:),fspecfin(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: ndim0g(:)
 INTEGER(KIND=JPIM), ALLOCATABLE :: INSNAX(:),INSMAX(:)

 REAL(KIND=JPRB), ALLOCATABLE :: sp_oro(:)

 LOGICAL :: do_spectral = .TRUE.
 LOGICAL :: lnoextz = .FALSE.

 CONTAINS

! -------------------------------------------------
! -------------------------------------------------
! -------------------------------------------------
SUBROUTINE clear_spectral

 !
 ! Clear spectral arrays
 !

 IMPLICIT NONE

 INTERFACE
#include "etrans_end.h"
 END INTERFACE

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

 INTERFACE
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "etrans_inq.h"
 END INTERFACE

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
 exty   = geo%nlat_e
 truncx = geo%truncx
 truncy = geo%truncy
 IF(    exty /= 0 .OR. &
    ( truncx == 0 .OR. &
      truncy == 0 ) ) THEN
   DIMX = GEO%NLON
   DIMY = GEO%NLAT
   NDGUX = DIMY - EXTY
 ELSE
   NDGUX = GEO%NLAT
   DIMX = (GEO%TRUNCX+1)*2
   DIMY = (GEO%TRUNCY+1)*2
   EXTY = DIMY - NDGUX
   LNOEXTZ = .TRUE.
 ENDIF

 ALLOCATE(insnax(0:truncx))
 ALLOCATE(insmax(0:truncy))
 CALL ELLIPS(truncy,truncx,INSNAX,INSMAX)

 call setup_trans0(ldmpoff=.TRUE.)

 !
 ! Define grid shape
 !
 
 ALLOCATE(kloen(dimy))
 IF(LNOEXTZ) THEN
   kloen = dimx - EXTY
 ELSE
   kloen = dimx
 ENDIF
 call esetup_trans(kmsmax=truncx,ksmax=truncy,kdgux=ndgux,kdgl=dimy,&
   &kloen=kloen,pexwn=z_exwn,peywn=z_eywn,LDGRIDONLY=LNOEXTZ)

 !
 ! Load spectral array index table
 !

 ALLOCATE(   kesm0(0:truncx))
 ALLOCATE(ispecini(0:truncx))
 ALLOCATE(ispecfin(0:truncx))
 ALLOCATE(  ndim0g(0:truncx))

 IF(LNOEXTZ) THEN
   call etrans_inq(kgptot=ngptot)
 ELSE
   call etrans_inq(kgptot=ngptot,kspec=nspec,kesm0=kesm0,kdim0g=ndim0g)
 ENDIF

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


INTERFACE
#include "edir_trans.h"
END INTERFACE

 INTEGER(KIND=jpim), INTENT(INOUT) :: kx,ky,ksp
 REAL(KIND=jprb), INTENT(INOUT) :: p1d(ksp),p2d(kx,ky) 

 ! Local

 INTEGER(KIND=JPIM) :: jj

 REAL(KIND=JPRB),ALLOCATABLE :: zspbuf(:,:),zgpbuf(:,:,:)

 !------------------------------------------------------

 IF ( kx /= dimx .OR. ky /= dimy ) THEN
    WRITE(6,*)'Your field does not match the expected size'
    WRITE(6,*)'Input',kx,ky
    WRITE(6,*)'Setup',dimx,dimy
    CALL abort
 ENDIF

 IF(.NOT.ALLOCATED(zgpbuf)) ALLOCATE(zgpbuf(ngptot,1,1))
 IF(.NOT.ALLOCATED(zspbuf)) ALLOCATE(zspbuf(1,nspec))

 DO jj=1,dimy
  zgpbuf(dimx*(jj-1)+1:dimx*(jj-1)+dimx,1,1)=p2d(:,jj)
 ENDDO

 zspbuf=0._jprb
 CALL edir_trans(pspscalar=zspbuf,pgp=zgpbuf)
 p1d = zspbuf(1,:)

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

 INTERFACE
#include "einv_trans.h"
 END INTERFACE

 INTEGER(KIND=jpim), INTENT(INOUT) :: kx,ky,ksp
 REAL(KIND=jprb), INTENT(INOUT) :: p1d(ksp),p2d(kx,ky) 

 ! Local

 INTEGER(KIND=JPIM) :: jj

 REAL(KIND=JPRB),ALLOCATABLE,SAVE :: zspbuf(:,:),zgpbuf(:,:,:)

 !------------------------------------------------------

 IF ( kx /= dimx .OR. ky /= dimy ) THEN
    WRITE(6,*)'Your field does not match the expected size'
    WRITE(6,*)'Input',kx,ky
    WRITE(6,*)'Setup',dimx,dimy
    CALL abort
 ENDIF

 IF(.NOT.ALLOCATED(zspbuf)) ALLOCATE(zspbuf(1,nspec))
 IF(.NOT.ALLOCATED(zgpbuf)) ALLOCATE(zgpbuf(ngptot,1,1))

 zspbuf(1,:)=p1d
 CALL einv_trans(pspscalar=zspbuf,pgp=zgpbuf)

 ! Load gridpoint array, one row per latitude row

 DO jj=1,dimy
  p2d(:,jj)=zgpbuf(dimx*(jj-1)+1:dimx*jj,1,1)
 ENDDO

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

INTEGER(KIND=JPIM) :: INSNAX(0:truncx),INSMAX(0:truncy)

INTEGER(KIND=JPIM) :: II, ISP, JLEV, JM, JN


!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

CALL ELLIPS(truncy,truncx,INSNAX,INSMAX)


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

END MODULE spectral
