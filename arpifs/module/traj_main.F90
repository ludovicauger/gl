MODULE TRAJ_MAIN

!     Purpose.
!     --------
!       Manage main trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 09-10-01
!        Modified : 02-09-16 G. Desroziers - also treat Aladin mean wind trajectory

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULOUT, NULERR
USE YOMDIM, ONLY: NFLEVG, NFLEVL, NSPEC2, NS3D, NPROMA, NGPBLKS
USE YOMCT0, ONLY: LIFSTRAJ, LELAM
USE TRAJ_UTILITY

IMPLICIT NONE
SAVE

REAL_B, ALLOCATABLE :: TRAJ_SP3D(:,:,:,:), TRAJ_SP2D(:,:)
REAL_B, ALLOCATABLE :: TRAJ_SP1D(:,:,:)
REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_GRD(:,:,:,:)

PRIVATE
PUBLIC ALLOCATE_TRAJ_MAIN, DEALLOCATE_TRAJ_MAIN, &
     & STORE_TRAJ_MAIN, READ_TRAJ_MAIN, &
     & GET_TRAJ_SPEC, GET_TRAJ_GRID

CONTAINS

!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_MAIN

USE YOMDIM, ONLY: NG3D0, NG2D0, LSPO3, LGPO3
IMPLICIT NONE

! Spectral trajectory
! -------------------
IF (LTRAJHR) THEN
  NSPTRAJ=4  ! Vor, Div, Tem, Hum
  IF (LSPO3.OR.LGPO3) NSPTRAJ=NSPTRAJ+1
ELSE
  NSPTRAJ=NS3D
ENDIF
IF (LTRAJGP.OR.LIFSTRAJ) THEN
  NSTEPTRAJ_SPEC=1
ELSE
  NSTEPTRAJ_SPEC=NSTEPTRAJ
ENDIF
ALLOCATE(TRAJ_SP3D(NFLEVL,NSPEC2,NSPTRAJ,NSTEPTRAJ_SPEC))
ALLOCATE(TRAJ_SP2D(NSPEC2,NSTEPTRAJ_SPEC))
IF (LELAM) ALLOCATE(TRAJ_SP1D(NFLEVL,2,NSTEPTRAJ_SPEC))
TRAJ_SP3D(:,:,:,:) = HUGE(TRAJ_SP3D)
TRAJ_SP2D(:,:) = HUGE(TRAJ_SP2D)
IF (LELAM) TRAJ_SP1D(:,:,:) = HUGE(TRAJ_SP1D)
WRITE(NULOUT,*)'TRAJ_SP3D ALLOCATED ',SIZE(TRAJ_SP3D),SHAPE(TRAJ_SP3D)
WRITE(NULOUT,*)'TRAJ_SP2D ALLOCATED ',SIZE(TRAJ_SP2D),SHAPE(TRAJ_SP2D)
IF (LELAM) THEN
  WRITE(NULOUT,*)'TRAJ_SP1D ALLOCATED ',SIZE(TRAJ_SP1D),SHAPE(TRAJ_SP1D)
ENDIF

! Grid point trajectory
! ---------------------
NGPTRAJ=NG3D0*NFLEVG+NG2D0
IF (LTRAJGP) THEN
  ALLOCATE(TRAJ_GRD(NPROMA,NGPTRAJ,NGPBLKS,NSTEPTRAJ))
  TRAJ_GRD(:,:,:,:) = HUGE(TRAJ_GRD)
  WRITE(NULOUT,*)'TRAJ_GRD ALLOCATED ',SIZE(TRAJ_GRD),SHAPE(TRAJ_GRD)
ENDIF

RETURN
END SUBROUTINE ALLOCATE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_MAIN

IF (ALLOCATED(TRAJ_SP3D)) DEALLOCATE (TRAJ_SP3D)
IF (ALLOCATED(TRAJ_SP2D)) DEALLOCATE (TRAJ_SP2D)
IF (ALLOCATED(TRAJ_SP1D)) DEALLOCATE (TRAJ_SP1D)
IF (ALLOCATED(TRAJ_GRD )) DEALLOCATE (TRAJ_GRD)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_MAIN(PSP3D,PSPSP,PSP1D,PGRID,KDFLD,KSTEP)

USE YOMVAR, ONLY: NUPTRA
USE YOMDYN, ONLY: TSTEP
USE YOMCT0, ONLY: NSTART, LSPRT
USE YOMDIM, ONLY: LGPQ, LGPO3
USE PTRGPP, ONLY: MTT0, MQT0, MO3T0

IMPLICIT NONE

REAL_B,INTENT(IN):: PSP3D(NFLEVL,NSPEC2,NS3D),PSPSP(NSPEC2)
REAL_B,INTENT(IN):: PSP1D(NFLEVL,2)
REAL_B,INTENT(IN):: PGRID(NPROMA,kdfld,NGPBLKS)
INTEGER_M,INTENT(IN):: kdfld,kstep

REAL_B, ALLOCATABLE :: ZGP(:,:,:), ZSP(:,:)
INTEGER_M:: istep,jstep
CHARACTER(LEN=18) :: cfile

INTERFACE
#include "dir_trans.h"
END INTERFACE

istep=MSTEPTRAJ(kstep)

IF (istep>0) THEN
  IF (LIFSTRAJ) THEN
    IF (NS3D>NSPTRAJ) CALL ABOR1('STORE_TRAJ_MAIN: NS3D>NSPTRAJ')

    ALLOCATE(TRAJ_BUF(NFLEVL,NSPEC2,NSPTRAJ))
    TRAJ_BUF(:,:,1:NS3D)=PSP3D(:,:,:)

    IF (LSPRT.OR.LGPQ.OR.LGPO3) THEN
      ALLOCATE(ZGP(NPROMA,NFLEVL,NGPBLKS))
      ALLOCATE(ZSP(NFLEVL,NSPEC2))
      IF (LSPRT) THEN  ! Grid-point array has real temperature
        ZGP(:,:,:)=PGRID(:,MTT0:MTT0+NFLEVL-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA)
        TRAJ_BUF(:,:,3)=ZSP(:,:)
      ENDIF
      IF (LGPQ) THEN
        ZGP(:,:,:)=PGRID(:,MQT0:MQT0+NFLEVL-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA)
        TRAJ_BUF(:,:,4)=ZSP(:,:)
      ENDIF
      IF (LGPO3) THEN
        ZGP(:,:,:)=PGRID(:,MO3T0:MO3T0+NFLEVL-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA)
        TRAJ_BUF(:,:,5)=ZSP(:,:)
      ENDIF
      DEALLOCATE(ZGP)
      DEALLOCATE(ZSP)
    ENDIF

    cfile(1:8)='trajspec'
    write(cfile( 9:12),'("_",I3.3)')nuptra
    write(cfile(13:18),'("_",I5.5)')istep
    jstep=NINT(REAL(kstep,JPRB)*TSTEP/3600._JPRB)
    traj_grib%nsec1(16)=jstep
    CALL WRITE_SPEC_GRIB(cfile,traj_grib,mtype_spec_traj, &
                       & nsptraj,1,TRAJ_BUF,PSPSP)
    DEALLOCATE(TRAJ_BUF)
  ELSE
    IF (LTRAJGP) THEN
      IF(.NOT.ALLOCATED(TRAJ_GRD))&
       & CALL ABOR1('STORE_TRAJ_MAIN:TRAJ_GRD NOT ALLOCATED')
      IF(ISTEP > UBOUND(TRAJ_GRD,4)) THEN
        WRITE(NULERR,*)ISTEP,UBOUND(TRAJ_GRD,4)
        CALL ABOR1('STORE_TRAJ_MAIN:TRAJ_GRD TO SMALL')
      ENDIF
      TRAJ_GRD(:,:,:,istep)=PGRID(:,1:ngptraj,:)
    ENDIF
    IF(.NOT.LTRAJGP .OR. kstep <= NSTART) THEN
      IF(.NOT.ALLOCATED(TRAJ_SP3D))&
       & CALL ABOR1('STORE_TRAJ_MAIN:TRAJ_SP3D NOT ALLOCATED')
      IF(ISTEP > UBOUND(TRAJ_SP3D,4)) THEN
        WRITE(NULERR,*)ISTEP,UBOUND(TRAJ_SP3D,4)
        CALL ABOR1('STORE_TRAJ_MAIN:TRAJ_SP3D TO SMALL')
      ENDIF
      TRAJ_SP3D(:,:,:,istep)=PSP3D(:,:,:)
      TRAJ_SP2D(:,istep)=PSPSP(:)
      IF (LELAM) TRAJ_SP1D(:,:,istep)=PSP1D(:,:)
    ENDIF
  ENDIF
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SPEC(PSP3D,PSPSP,PSP1D,KSTEP)

IMPLICIT NONE

REAL_B,INTENT(OUT):: PSP3D(NFLEVL,NSPEC2,NS3D), PSPSP(NSPEC2)
REAL_B,INTENT(OUT):: PSP1D(NFLEVL,2)
INTEGER_M,OPTIONAL,INTENT(IN):: KSTEP
INTEGER_M:: istep

IF (PRESENT(kstep)) THEN
  istep=ITRAJ_STEP(kstep)
ELSE
  istep=1
ENDIF
IF(.NOT.ALLOCATED(TRAJ_SP3D))&
 & CALL ABOR1('GET_TRAJ_SPEC:TRAJ_SP3D NOT ALLOCATED')
IF(ISTEP > UBOUND(TRAJ_SP3D,4)) THEN
  WRITE(NULERR,*)ISTEP,UBOUND(TRAJ_SP3D,4)
  CALL ABOR1('GET_TRAJ_SPEC:TRAJ_SP3D TO SMALL')
ENDIF

PSP3D(:,:,:)=TRAJ_SP3D(:,:,:,istep)
PSPSP(:)=TRAJ_SP2D(:,istep)
IF (LELAM) PSP1D(:,:)=TRAJ_SP1D(:,:,istep)

RETURN
END SUBROUTINE GET_TRAJ_SPEC

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_GRID(PGRID,kdfld,kstep)

USE YOMDIM, ONLY: LVOR, LUVDER

IMPLICIT NONE
REAL_B,INTENT(OUT):: PGRID(NPROMA,kdfld,NGPBLKS)
INTEGER_M,INTENT(IN):: kdfld,kstep
INTEGER_M :: istep, ii, jj, ll
LOGICAL :: llder, lluvder, llvor
REAL_B, ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:), ZSPVOR(:,:), ZSPDIV(:,:)

INTERFACE
#include "inv_trans.h"
END INTERFACE

istep=ITRAJ_STEP(kstep)

IF (ltrajgp) THEN
  IF(.NOT.ALLOCATED(TRAJ_GRD))&
   & CALL ABOR1('GET_TRAJ_GRID:TRAJ_GRD NOT ALLOCATED')
  IF(ISTEP > UBOUND(TRAJ_GRD,4)) THEN
    WRITE(NULERR,*)ISTEP,UBOUND(TRAJ_GRD,4)
    CALL ABOR1('GET_TRAJ_GRID:TRAJ_GRD TO SMALL')
  ENDIF
  PGRID(:,1:ngptraj,:)=TRAJ_GRD(:,:,:,istep)
ELSE
  llder=.true.
  lluvder=LUVDER.AND.llder
  llvor  =LVOR  .AND.llder

  ALLOCATE(ZSPVOR(NFLEVL,NSPEC2))
  ALLOCATE(ZSPDIV(NFLEVL,NSPEC2))
  ALLOCATE(ZSP(1+NFLEVL*(nsptraj-2),NSPEC2))
  ALLOCATE(ZGP(NPROMA,NGPTRAJ,NGPBLKS))

  ZSPVOR(:,:)=traj_sp3d(:,:,1,istep)
  ZSPDIV(:,:)=traj_sp3d(:,:,2,istep)
  jj=1
  ZSP(jj,:)=traj_sp2d(:,istep)
  DO ii=3,NSPTRAJ
    DO ll=1,NFLEVL
      jj=jj+1
      ZSP(jj,:)=traj_sp3d(ll,:,ii,istep)
    ENDDO
  ENDDO

  CALL INV_TRANS(PSPVOR=ZSPVOR, PSPDIV=ZSPDIV, &
       &  PSPSCALAR=ZSP(:,:), PGP=ZGP(:,:,:), KPROMA=NPROMA, &
       &  LDSCDERS=llder,LDVORGP=llvor,LDDIVGP=llder,LDUVDER=lluvder)

  PGRID(:,1:ngptraj,:)=ZGP(:,:,:)

  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)
  DEALLOCATE(ZSP)
  DEALLOCATE(ZGP)
ENDIF

END SUBROUTINE GET_TRAJ_GRID

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJ_MAIN

USE YOMVAR, ONLY: NUPTRA
USE YOMDIM, ONLY: LVOR, LUVDER

IMPLICIT NONE

INTEGER_M :: istep, ii, jj, ll
REAL_B :: zsp2d(NSPEC2)
LOGICAL :: llder, lluvder, llvor
CHARACTER(LEN=18) :: cfile
REAL_B, ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:)

INTERFACE
#include "inv_trans.h"
END INTERFACE

ALLOCATE(TRAJ_BUF(NFLEVL,NSPEC2,NSPTRAJ))

DO istep=1,nsteptraj
  cfile(1:8)='trajspec'
  write(cfile( 9:12),'("_",I3.3)')nuptra
  write(cfile(13:18),'("_",I5.5)')istep
  CALL READ_SPEC_GRIB(cfile,nsptraj,1,traj_buf(:,:,:),zsp2d(:))

  IF (ltrajgp) THEN

!   TRANSINV_MDL cannot be used because the number of fields in
!   SP5HV is hard wired inside TRANSINV_MDL. In particular, if LGPQ
!   and/or LGPO3, transforms would not be performed for these fields.

    llder=.true.
    lluvder=LUVDER.AND.llder
    llvor  =LVOR  .AND.llder

    ALLOCATE(ZSP(1+NFLEVL*(nsptraj-2),NSPEC2))
    ALLOCATE(ZGP(NPROMA,NGPTRAJ,NGPBLKS))

    jj=1
    ZSP(jj,:)=zsp2d
    DO ii=3,NSPTRAJ
      DO ll=1,NFLEVL
        jj=jj+1
        ZSP(jj,:)=traj_buf(ll,:,ii)
      ENDDO
    ENDDO

    CALL INV_TRANS(PSPVOR=traj_buf(:,:,1), PSPDIV=traj_buf(:,:,2), &
         &  PSPSCALAR=ZSP(:,:), PGP=ZGP(:,:,:), KPROMA=NPROMA, &
         &  LDSCDERS=llder,LDVORGP=llvor,LDDIVGP=llder,LDUVDER=lluvder)

     TRAJ_GRD(:,:,:,istep)=ZGP

    DEALLOCATE(ZSP)
    DEALLOCATE(ZGP)
  ELSE
    traj_sp3d(:,:,:,istep)=traj_buf(:,:,:)
    traj_sp2d(:,istep)=zsp2d(:)
  ENDIF
ENDDO

DEALLOCATE(TRAJ_BUF)

RETURN
END SUBROUTINE READ_TRAJ_MAIN

!-----------------------------------------------------------------------

END MODULE TRAJ_MAIN
