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
!        O.Spaniel    : 03-04-15 cleaning-ordering of declaration
!        Modified : 03-03-31 C. Fischer - readapted Aladin mean wind to control_vectors

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULOUT, NULERR
USE YOMCT0, ONLY: NSTART, NSTOP, LIFSTRAJ, LSPRT, LELAM
USE YOMVAR, ONLY: NUPTRA
USE YOMDYN, ONLY: TSTEP
USE YOMDIM, ONLY: NFLEVG, NFLEVL, NSPEC2, NS3D, NPROMA, NGPBLKS, &
                & NG3D0, NG2D0, LSPO3, LGPO3, LGPQ, LVOR, LUVDER, &
                & NMSMAX, NS1D
USE YOMMP , ONLY: NBSETLEV, NBSETSP, MYSETV
USE YOMNMIA,ONLY: NITNMI
USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE PTRGPP, ONLY: MTT0, MQT0, MO3T0
USE SPECTRAL_FIELDS
USE TRAJ_DATA, ONLY: TRAJ_SPEC, TRAJ_GRD, TRAJ_BUF, NSMAX_TRAJ, &
                   & LTRAJHR, LTRAJGP, NSTEPTRAJ, MSTART, NSPTRAJ, NGPTRAJ, &
                   & MSTEPTRAJW, MSTEPTRAJR

IMPLICIT NONE

PRIVATE
PUBLIC ALLOCATE_TRAJ_MAIN, DEALLOCATE_TRAJ_MAIN, &
     & STORE_TRAJ_MAIN, READ_TRAJ_MAIN, &
     & GET_TRAJ_SPEC, GET_TRAJ_GRID

INTERFACE
#include "dir_trans.h"
#include "inv_trans.h"
END INTERFACE

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_MAIN

INTEGER_M :: ii, igribsp3(5), igribsp2(1),jstep

! Spectral trajectory
! -------------------
igribsp3(1)=NGRBVO
igribsp3(2)=NGRBD
igribsp3(3)=NGRBT
igribsp3(4)=NGRBQ
igribsp3(5)=NGRBO3
igribsp2(1)=NGRBLNSP

IF (LTRAJHR) THEN
  NSPTRAJ=4  ! Vor, Div, Tem, Hum
  IF (LSPO3.OR.LGPO3) NSPTRAJ=NSPTRAJ+1
ELSE
  NSPTRAJ=NS3D
ENDIF
IF (LTRAJGP.OR.LIFSTRAJ) THEN
  ALLOCATE(TRAJ_SPEC(mstart:mstart))
  CALL ALLOCATE_SPEC(TRAJ_SPEC(mstart),NSMAX_TRAJ,NMSMAX,NSPTRAJ,1,NS1D, &
                   & igribsp3(1:NSPTRAJ),igribsp2(1))
ELSE
  ALLOCATE(TRAJ_SPEC(NSTEPTRAJ))
  DO ii=1,NSTEPTRAJ
    CALL ALLOCATE_SPEC(TRAJ_SPEC(ii),NSMAX_TRAJ,NMSMAX,NSPTRAJ,1,NS1D, &
                     & igribsp3(1:NSPTRAJ),igribsp2(1))
  ENDDO
ENDIF
WRITE(NULOUT,9)'TRAJ_SPEC ',SIZE(TRAJ_SPEC)

! Grid point trajectory
! ---------------------
NGPTRAJ=NG3D0*NFLEVG+NG2D0
IF (LTRAJGP) THEN
  ALLOCATE(TRAJ_GRD(NPROMA,NGPTRAJ,NGPBLKS,NSTEPTRAJ))
!$OMP PARALLEL DO PRIVATE(JSTEP)
  do jstep=1,NSTEPTRAJ
    TRAJ_GRD(:,:,:,jstep) = HUGE(TRAJ_GRD)
  enddo
!$OMP END PARALLEL DO
  WRITE(NULOUT,9)'TRAJ_GRD  ',SIZE(TRAJ_GRD),SHAPE(TRAJ_GRD)
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALLOCATE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_MAIN
INTEGER_M :: ii
IF (LTRAJGP.OR.LIFSTRAJ) THEN
  CALL DEALLOCATE_SPEC(TRAJ_SPEC(mstart))
ELSE
  DO ii=1,NSTEPTRAJ
    CALL DEALLOCATE_SPEC(TRAJ_SPEC(ii))
  ENDDO
ENDIF
DEALLOCATE(TRAJ_SPEC)
WRITE(NULOUT,*)'TRAJ_SPEC DEALLOCATED'
IF (ALLOCATED(TRAJ_GRD)) DEALLOCATE (TRAJ_GRD)
WRITE(NULOUT,*)'TRAJ_GRD DEALLOCATED'

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_MAIN(PSP3D,PSPSP,PSP1D,PGRID,KDFLD,KSTEP)

INTEGER_M,INTENT(IN):: kdfld,kstep
REAL_B,INTENT(IN):: PSP3D(NFLEVL,NSPEC2,NS3D),PSPSP(NSPEC2)
REAL_B,INTENT(IN):: PSP1D(NFLEVL,NS1D)
REAL_B,INTENT(IN):: PGRID(NPROMA,kdfld,NGPBLKS)

REAL_B, ALLOCATABLE :: ZGP(:,:,:), ZSP(:,:)
INTEGER_M :: IVSETSC(NFLEVG)
INTEGER_M:: istep
CHARACTER(LEN=20) :: cfile

istep=MSTEPTRAJW(kstep)

IF (istep>0) THEN
  IF (LIFSTRAJ) THEN
    IF (NS3D>NSPTRAJ) CALL ABOR1('STORE_TRAJ_MAIN: NS3D>NSPTRAJ')

    ALLOCATE(TRAJ_BUF(NFLEVL,NSPEC2,NSPTRAJ))
    TRAJ_BUF(:,:,1:NS3D)=PSP3D(:,:,:)

    IF (LSPRT.OR.LGPQ.OR.LGPO3) THEN
      ALLOCATE(ZGP(NPROMA,NFLEVG,NGPBLKS))
      ALLOCATE(ZSP(NFLEVL,NSPEC2))
      IVSETSC=NBSETLEV
      IF (LSPRT) THEN  ! Grid-point array has real temperature
        ZGP(:,:,:)=PGRID(:,MTT0:MTT0+NFLEVG-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA, KVSETSC=IVSETSC)
        TRAJ_BUF(:,:,3)=ZSP(:,:)
      ENDIF
      IF (LGPQ) THEN
        ZGP(:,:,:)=PGRID(:,MQT0:MQT0+NFLEVG-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA, KVSETSC=IVSETSC)
        TRAJ_BUF(:,:,4)=ZSP(:,:)
      ENDIF
      IF (LGPO3) THEN
        ZGP(:,:,:)=PGRID(:,MO3T0:MO3T0+NFLEVG-1,:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=ZGP, KPROMA=NPROMA, KVSETSC=IVSETSC)
        TRAJ_BUF(:,:,5)=ZSP(:,:)
      ENDIF
      DEALLOCATE(ZGP)
      DEALLOCATE(ZSP)
    ENDIF

    cfile(1:20)='TRAJHR00/trajspec000'
    write(cfile( 7: 8),'(I2.2)')nuptra
    write(cfile(18:20),'(I3.3)')istep
    write(nulout,*)'Saving main trajectory in ',cfile

    CALL copy_spa_spec(NSPTRAJ,1,NS1D,TRAJ_BUF,PSPSP,PSP1D,traj_spec(mstart))
    CALL WRITE_SPEC(cfile,traj_spec(mstart))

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
    IF(.NOT.LTRAJGP .OR. kstep==NSTART) THEN
      CALL copy_spa_spec(NS3D,1,NS1D,PSP3D,PSPSP,PSP1D,traj_spec(istep))
    ENDIF
  ENDIF
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_MAIN

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SPEC(PSP3D,PSPSP,PSP1D,KSTEP)

REAL_B, INTENT(OUT) :: PSP3D(NFLEVL,NSPEC2,NS3D),PSPSP(NSPEC2)
REAL_B, INTENT(OUT) :: PSP1D(NFLEVL,NS1D)
INTEGER_M, OPTIONAL, INTENT(IN) :: KSTEP
INTEGER_M :: istep, ii, jf
REAL_B, ALLOCATABLE :: ZGP(:,:,:)
REAL_B, ALLOCATABLE :: ZSPVOR(:,:), ZSPDIV(:,:), ZSP(:,:)
INTEGER_M :: IVSETSC(1+2*NFLEVG)

IF (PRESENT(kstep)) THEN
  istep=MSTEPTRAJR(kstep)
  IF (istep<1) CALL ABOR1('GET_TRAJ_SPEC: istep<1')
ELSE
  istep=MSTART
  IF (istep<1) CALL ABOR1('GET_TRAJ_SPEC: MSTART<1')
ENDIF

IF (.NOT.ltrajgp .OR. istep==MSTART) THEN
  CALL copy_spec_spa(NS3D,1,NS1D,traj_spec(istep),PSP3D,PSPSP,PSP1D)
ELSE
  ALLOCATE(ZGP(NPROMA,NGPTRAJ,NGPBLKS))
  ZGP(:,:,:)=TRAJ_GRD(:,:,:,istep)

  ALLOCATE(ZSPVOR(NFLEVL,NSPEC2))
  ALLOCATE(ZSPDIV(NFLEVL,NSPEC2))
  ALLOCATE(ZSP(NFLEVL*(NS3D-2)+1,NSPEC2))
  ii=0
  IVSETSC(ii+1:ii+NFLEVG)=NBSETLEV
  ii=ii+NFLEVG
  IVSETSC(ii+1:ii+NFLEVG)=NBSETLEV
  ii=ii+NFLEVG
  IVSETSC(ii+1)=NBSETSP
  CALL DIR_TRANS(PSPVOR=ZSPVOR, PSPDIV=ZSPDIV ,PSPSCALAR=ZSP, &
               & KPROMA=NPROMA, PGP=ZGP, KVSETUV=NBSETLEV, KVSETSC=IVSETSC)

  PSP3D(:,:,1)=ZSPVOR(:,:)
  PSP3D(:,:,2)=ZSPDIV(:,:)
  ii=0
  DO jf=3,NS3D
    PSP3D(:,:,jf)=ZSP(ii+1:ii+NFLEVL,:)
    ii=ii+NFLEVL
  ENDDO
  PSPSP(:)=ZSP(ii+1,:)

  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)
  DEALLOCATE(ZSP)
  DEALLOCATE(ZGP)
ENDIF

RETURN
END SUBROUTINE GET_TRAJ_SPEC

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_GRID(PGRID,kdfld,kstep)

REAL_B,INTENT(OUT):: PGRID(NPROMA,kdfld,NGPBLKS)
INTEGER_M,INTENT(IN):: kdfld,kstep
INTEGER_M :: istep, ii, jj, ll, ist,jblk
LOGICAL :: llder, lluvder, llvor
REAL_B, ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:), ZSPVOR(:,:), ZSPDIV(:,:)
REAL_B, ALLOCATABLE :: ZSPEC(:,:,:), ZSP1D(:,:)
INTEGER_M :: IVSETSC(1+(NSPTRAJ-2)*NFLEVG)

istep=MSTEPTRAJR(kstep)

IF (ltrajgp) THEN
  IF(.NOT.ALLOCATED(TRAJ_GRD))&
   & CALL ABOR1('GET_TRAJ_GRID:TRAJ_GRD NOT ALLOCATED')
  IF(ISTEP > UBOUND(TRAJ_GRD,4)) THEN
    WRITE(NULERR,*)ISTEP,UBOUND(TRAJ_GRD,4)
    CALL ABOR1('GET_TRAJ_GRID:TRAJ_GRD TO SMALL')
  ENDIF
  call gstats(1050,0)
!$OMP PARALLEL DO PRIVATE(JBLK)
  do jblk=1,ngpblks
    PGRID(:,1:ngptraj,jblk)=TRAJ_GRD(:,:,jblk,istep)
  enddo
!$OMP END PARALLEL DO
  call gstats(1050,1)
ELSE
  llder=.true.
  lluvder=LUVDER.AND.llder
  llvor  =LVOR  .AND.llder

  ALLOCATE(ZSPEC(NFLEVL,NSPEC2,nsptraj))
  ALLOCATE(ZSPVOR(NFLEVL,NSPEC2))
  ALLOCATE(ZSPDIV(NFLEVL,NSPEC2))
  ALLOCATE(ZSP(1+NFLEVL*(nsptraj-2),NSPEC2))
  ALLOCATE(ZGP(NPROMA,NGPTRAJ,NGPBLKS))
  ALLOCATE(ZSP1D(NFLEVL,NS1D))

  ZGP(:,:,:)=_ZERO_

  CALL copy_spec_spa(nsptraj,1,ns1d,traj_spec(istep),ZSPEC,ZSP(1,:),ZSP1D)
  ZSPVOR(:,:)=ZSPEC(:,:,1)
  ZSPDIV(:,:)=ZSPEC(:,:,2)
  IF(NBSETSP == MYSETV) THEN
    jj=1
  ELSE
    jj=0
  ENDIF
  DO ii=3,NSPTRAJ
    DO ll=1,NFLEVL
      jj=jj+1
      ZSP(jj,:)=ZSPEC(ll,:,ii)
    ENDDO
  ENDDO

  IVSETSC(1)=NBSETSP
  jj=1
  DO ii=3,NSPTRAJ
    IVSETSC(jj+1:jj+NFLEVG)=NBSETLEV(:)
    jj=jj+NFLEVG
  ENDDO

  IST=(NSPTRAJ-2)*NFLEVG
  IF(NBSETSP == MYSETV) IST=IST+1
  CALL INV_TRANS(PSPVOR=ZSPVOR, PSPDIV=ZSPDIV, &
       &  PSPSCALAR=ZSP(1:IST,:), PGP=ZGP(:,:,:), KPROMA=NPROMA, &
       &  LDSCDERS=llder,LDVORGP=llvor,LDDIVGP=llder,LDUVDER=lluvder, &
       &  KVSETUV=NBSETLEV,KVSETSC=IVSETSC)

  PGRID(:,1:ngptraj,:)=ZGP(:,:,:)

  DEALLOCATE(ZSPEC)
  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)
  DEALLOCATE(ZSP)
  DEALLOCATE(ZGP)
  DEALLOCATE(ZSP1D)
ENDIF

RETURN
END SUBROUTINE GET_TRAJ_GRID

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJ_MAIN(kstep)

INTEGER_M, INTENT(IN) :: kstep
INTEGER_M :: ii, jj, ll, jstep, ist
REAL_B :: zsp2d(NSPEC2), zsp1d(NFLEVL,NS1D)
LOGICAL :: llder, lluvder, llvor
CHARACTER(LEN=20) :: cfile
REAL_B, ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:)
INTEGER_M :: IVSETSC(1+(NSPTRAJ-2)*NFLEVG)

cfile(1:20)='TRAJHR00/trajspec000'
write(cfile( 7: 8),'(I2.2)')nuptra
write(cfile(18:20),'(I3.3)')kstep

write(nulout,*)'Reading main trajectory from ',cfile
IF (ltrajgp) THEN
  jstep=MSTART
ELSE
  jstep=kstep
ENDIF

CALL READ_SPEC(cfile,traj_spec(jstep))

IF (ltrajgp) THEN

  ALLOCATE(TRAJ_BUF(NFLEVL,NSPEC2,NSPTRAJ))

  CALL copy_spec_spa(NSPTRAJ,1,NS1D,traj_spec(jstep),traj_buf,zsp2d,zsp1d)

! TRANSINV_MDL cannot be used because the number of fields in
! SP5HV is hard wired inside TRANSINV_MDL. In particular, if LGPQ
! and/or LGPO3, transforms would not be performed for these fields.

  llder=.true.
  lluvder=LUVDER.AND.llder
  llvor  =LVOR  .AND.llder

  ALLOCATE(ZSP(1+NFLEVL*(nsptraj-2),NSPEC2))
  ALLOCATE(ZGP(NPROMA,NGPTRAJ,NGPBLKS))

  ZGP(:,:,:)=_ZERO_

  IF(NBSETSP == MYSETV) THEN
    jj=1
    ZSP(jj,:)=zsp2d
  ELSE
    jj=0
  ENDIF
  DO ii=3,NSPTRAJ
    DO ll=1,NFLEVL
      jj=jj+1
      ZSP(jj,:)=traj_buf(ll,:,ii)
    ENDDO
  ENDDO

  IVSETSC(1)=NBSETSP
  jj=1
  DO ii=3,NSPTRAJ
    IVSETSC(jj+1:jj+NFLEVG)=NBSETLEV(:)
    jj=jj+NFLEVG
  ENDDO

  IST=(NSPTRAJ-2)*NFLEVG
  IF(NBSETSP == MYSETV) IST=IST+1
  CALL INV_TRANS(PSPVOR=traj_buf(:,:,1), PSPDIV=traj_buf(:,:,2), &
       &  PSPSCALAR=ZSP(1:IST,:), PGP=ZGP(:,:,:), KPROMA=NPROMA, &
       &  LDSCDERS=llder,LDVORGP=llvor,LDDIVGP=llder,LDUVDER=lluvder, &
       &  KVSETUV=NBSETLEV,KVSETSC=IVSETSC)

  TRAJ_GRD(:,:,:,kstep)=ZGP

  DEALLOCATE(ZSP)
  DEALLOCATE(ZGP)
  DEALLOCATE(TRAJ_BUF)
ENDIF

RETURN
END SUBROUTINE READ_TRAJ_MAIN

!-----------------------------------------------------------------------

END MODULE TRAJ_MAIN
