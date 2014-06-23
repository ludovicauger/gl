SUBROUTINE STORE_TRAJ_MAIN(PSP3D,PSPSP,PSP1D,PGMV,PGMVS,PGFL,KSTEP,LDREADGPTRAJ,PTRAJEC)

!**** *STORE_TRAJ_MAIN* - Storing main model trajectory from NL model

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PSP*     : Spectral fields
! PGMV     : GMV variables
! PGMVS    : GMVS variables
! PGFL     : GFL variables
! KSTEP    : Actual model time step
! LDREADGPTRAJ : logical specifying kind of trajectory

!     ==== INPUT/OUTPUT ===
! PTRAJEC  : Trajectory structure

!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : August, 2013 F. VANA (c) ECMWF
!                 copied from the old module TRAJ_MAIN_MOD

!     MODIFICATIONS.
!     --------------

! ------------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT, NULERR
USE YOMCT0,   ONLY : NSTART, NSTOP, LIFSTRAJ, LSPRT, NINTERPTRAJ
USE YOMVAR,   ONLY : NUPTRA, MUPTRA, FILTERFACTOR, FILTEREXPO, FILTERRESOL
USE YOMDIM,   ONLY : YRDIM
USE YOMDIMV,  ONLY : YRDIMV
USE YOMDIMF,  ONLY : YRDIMF
USE YOMMP,    ONLY : YRMP
USE YOMTRAJ,  ONLY : TRAJ_BUF, BCKG_SPEC, LPRTTRAJ, LTRAJGP, NSPTRAJ, &
 & TRAJ_TYPE, MSTEPTRAJW, MIOTRAJMAIN, &
 & MTYPE_MAIN3_TRAJ, MTYPE_MAIN2_TRAJ, MAIN_GRIB, MBACKGR_GRIB 
USE YOM_YGFL, ONLY : YGFL
USE YOMGMV,   ONLY : YRGMV
USE YOMGMV5,  ONLY : YRGMV5
USE YOMGEM,   ONLY : YRGEM
USE YOMCST,   ONLY : RD
USE YOMOPH,   ONLY : CFNTRAJHRGRID, CFNTRAJHRSPEC, CFNTRAJBGGRID, CFNTRAJBGSPEC
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

! ------------------------------------------------------------------------------------
#include "dir_trans.h"

#include "abor1.intfb.h"
#include "copy_spa2spec.intfb.h"
#include "write_spec.intfb.h"
#include "write_grid_traj.intfb.h"


! ------------------------------------------------------------------------------------

REAL(KIND=JPRB),INTENT(IN):: PSP3D(:,:,:),PSPSP(:)
REAL(KIND=JPRB),INTENT(IN):: PSP1D(:,:)
REAL(KIND=JPRB),INTENT(IN):: PGMV(:,:,:,:)
REAL(KIND=JPRB),INTENT(IN):: PGMVS(:,:,:)
REAL(KIND=JPRB),INTENT(IN):: PGFL(:,:,:,:)
TYPE(TRAJ_TYPE), INTENT(INOUT) :: PTRAJEC
INTEGER(KIND=JPIM),INTENT(IN):: KSTEP
LOGICAL,INTENT(IN):: LDREADGPTRAJ

! ------------------------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:)
REAL(KIND=JPRB) :: ZR(YRDIM%NPROMA,YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: IVSETSC(YRDIMV%NFLEVG)
INTEGER(KIND=JPIM):: ISTEP,JSTEP,JGFL,IGP,IFLD 
INTEGER(KIND=JPIM):: JKGLO,ICEND,IBL,JBL,JFLD,J
INTEGER(KIND=JPIM):: IGPX(YGFL%NUMFLDS)
CHARACTER(LEN=17) :: CLFILE
LOGICAL :: LLFIRST,LLAST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM):: IFLDS,I2DFLDS,I3DFLDS,JJ
! ------------------------------------------------------------------------------------
! Needs to be in this position because of bug in pgf90 5.2-4
#include "gprcp.intfb.h"

! ------------------------------------------------------------------------------------
ASSOCIATE(YT0=>YRGMV%YT0, &
 & NS3D=>YRDIMF%NS3D, NS1D=>YRDIMF%NS1D, &
 & YT5=>YRGMV5%YT5, &
 & YQ=>YGFL%YQ, YO3=>YGFL%YO3, YCOMP=>YGFL%YCOMP)
IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_MAIN',0,ZHOOK_HANDLE)
ISTEP=MSTEPTRAJW(KSTEP)
IF (istep>0) THEN
  IF (istep == 1) THEN
    llfirst = .TRUE.
  ELSE
    llfirst = .FALSE.
  ENDIF
  IF (LIFSTRAJ) THEN
    IF(MIOTRAJMAIN(istep)== -1) THEN
      DO JSTEP=1,istep-1
        IF(MIOTRAJMAIN(jstep) /= jstep)THEN
          WRITE(NULERR,*)'HOLE IN MAIN TRAJ',jstep,ISTEP,MIOTRAJMAIN(jstep)
          CALL ABOR1('STORE_TRAJ_MAIN:HOLE')
        ENDIF
      ENDDO
      llast=.true.
      DO JSTEP=kstep+1,nstop
        IF(MSTEPTRAJW(JSTEP) > 0) llast=.false.
      ENDDO

      IF (LDREADGPTRAJ) THEN
        I3DFLDS=0
        DO JGFL=1,YGFL%NUMFLDS
          IF (YCOMP(JGFL)%LTRAJIO ) I3DFLDS=I3DFLDS+1
        ENDDO
        IF (I3DFLDS == 0) THEN
          WRITE(NULERR,*) 'NO GRIDPOINT FIELDS TO WRITE TO TRAJECTORY'
          CALL ABOR1('STORE_TRAJ_MAIN:I3DFLDS=0')
        ENDIF

        CLFILE(1:17)=CFNTRAJHRGRID

        write(clfile( 7: 8),'(I2.2)')nuptra
        write(nulout,*)'Saving main trajectory in ',clfile,' at step ',istep
        I2DFLDS=0
        IFLDS=YRDIMV%NFLEVG*I3DFLDS+I2DFLDS
        ALLOCATE(ZGP(YRDIM%NPROMA,IFLDS,YRDIM%NGPBLKS))

        CALL GSTATS(1938,0)
        IGP=1
        DO JGFL=1,YGFL%NUMFLDS
          IF ( YCOMP(JGFL)%LTRAJIO ) THEN
            IGPX(JGFL)=IGP
            IGP=IGP+YRDIMV%NFLEVG
          ENDIF
        ENDDO
        CALL GSTATS(1938,1)
        CALL GSTATS(1465,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JBL,JGFL)
        DO JBL=1,YRDIM%NGPBLKS
          DO JGFL=1,YGFL%NUMFLDS
            IF ( YCOMP(JGFL)%LTRAJIO ) THEN
              ZGP(:,IGPX(JGFL):IGPX(JGFL)+YRDIMV%NFLEVG-1,JBL)=PGFL(:,:,YCOMP(JGFL)%MP,JBL)
            ENDIF
          ENDDO
        ENDDO
!$OMP END PARALLEL DO 
        CALL GSTATS(1465,1)

        CALL WRITE_GRID_TRAJ(trim(clfile),main_grib,mtype_main3_traj,&
         & mtype_main2_traj,I3DFLDS,I2DFLDS,ZGP,PSPSP,NINTERPTRAJ,llfirst,llast)

        IF (istep==1 .AND. NUPTRA==0) THEN
          clfile(1:17)=CFNTRAJBGGRID
          do jj=0,muptra-1
            write(clfile( 7: 8),'(I2.2)')jj
            write(nulout,*)'Saving main background state in ',clfile,' at step ',istep
            CALL WRITE_GRID_TRAJ(trim(clfile),mbackgr_grib(jj),mtype_main3_traj,&
           & mtype_main2_traj,I3DFLDS,I2DFLDS,ZGP,PSPSP,NINTERPTRAJ,llfirst,.true.)
          enddo
        ENDIF

        DEALLOCATE(ZGP)

        MIOTRAJMAIN(ISTEP)=ISTEP
      ENDIF

      IF (NS3D>NSPTRAJ) CALL ABOR1('STORE_TRAJ_MAIN: NS3D>NSPTRAJ')

      ALLOCATE(TRAJ_BUF(YRDIMV%NFLEVL,YRDIM%NSPEC2,NSPTRAJ))
      CALL GSTATS(1465,0)
      IF (LDREADGPTRAJ) THEN
        IF (LSPRT) THEN
          IFLD=NSPTRAJ-1
        ELSE
          IFLD=NSPTRAJ
        ENDIF
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
        DO J=1,YRDIM%NSPEC2
          TRAJ_BUF(:,J,1:IFLD)=PSP3D(:,J,1:IFLD)
        ENDDO
!$OMP END PARALLEL DO
      ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
        DO J=1,YRDIM%NSPEC2
          TRAJ_BUF(:,J,1:NS3D)=PSP3D(:,J,:)
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
      CALL GSTATS(1465,1)

      IF (LSPRT.OR.(.NOT.LDREADGPTRAJ)) THEN
        ! Real temperature spectral fields are required for i/o.
        ! We use the fact that the grid-point array contains
        ! real temperature, and calculate spectral real temperature
        ! by performing a direct transform.

        ALLOCATE(ZSP(YRDIMV%NFLEVL,YRDIM%NSPEC2))
        IVSETSC(:)=YRMP%NBSETLEV(:)
        CALL DIR_TRANS(PSPSCALAR=ZSP, PGP=PGMV(:,:,YT0%MT,:), KPROMA=YRDIM%NPROMA,&
         & KVSETSC=IVSETSC)  
        CALL GSTATS(1465,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
        DO J=1,YRDIM%NSPEC2
          TRAJ_BUF(:,J,3)=ZSP(:,J)
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1465,1)
        IF (.NOT.LDREADGPTRAJ) THEN
          IF (YQ%LGP) THEN
            CALL DIR_TRANS(PSPSCALAR=ZSP,PGP=PGFL(:,:,YQ%MP,:), KPROMA=YRDIM%NPROMA,&
             & KVSETSC=IVSETSC)  
            CALL GSTATS(1465,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
            DO J=1,YRDIM%NSPEC2
              TRAJ_BUF(:,J,4)=ZSP(:,J)
            ENDDO
!$OMP END PARALLEL DO
            CALL GSTATS(1465,1)
          ENDIF
          IF (YO3%LGP) THEN
            CALL DIR_TRANS(PSPSCALAR=ZSP,PGP=PGFL(:,:,YO3%MP,:),KPROMA=YRDIM%NPROMA,&
             & KVSETSC=IVSETSC)  
            CALL GSTATS(1465,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
            DO J=1,YRDIM%NSPEC2
              TRAJ_BUF(:,J,5)=ZSP(:,J)
            ENDDO
!$OMP END PARALLEL DO
            CALL GSTATS(1465,1)
          ENDIF
        ENDIF
      ENDIF
      DEALLOCATE(ZSP)
      
      ! Spectral filtering of trajectories potentially applied
      ! Am,n=Am,n/(1+fac-1)*((n*(n+1)**(exp/2)/(N*(N+1)**(exp/2)

      CLFILE(1:17)=CFNTRAJHRSPEC

      write(clfile( 7: 8),'(I2.2)')nuptra
      !    write(clfile(18:20),'(I3.3)')istep
      ! Only Vor, Div, Tem are written out as spectral fields if LREADGPTRAJ
      CALL copy_spa2spec(NSPTRAJ,1,NS1D,TRAJ_BUF,PSPSP,PSP1D,ptrajec%spec)
      if (FILTERFACTOR==1.0_JPRB .OR. ptrajec%spec%nsmax < FILTERRESOL) then
        write(nulout,*)'GREPTRAJ Saving main trajectory in ',clfile,' at step ',istep
        CALL WRITE_SPEC(trim(clfile),ptrajec%spec,llfirst)
      else
        write(nulout,*)'GREPTRAJ Saving main trajectory in ',clfile,' at step ',istep,&
       & ' spectral filtering applied with fac=',FILTERFACTOR,' and exponent=',FILTEREXPO
        CALL WRITE_SPEC(trim(clfile),ptrajec%spec,llfirst,PFACTOR=FILTERFACTOR,&
         & PEXPO=FILTEREXPO)
      ENDIF

      IF (istep==1 .AND. NUPTRA==0) THEN
        clfile(1:17)=CFNTRAJBGSPEC
        do jj=0,muptra-1
          write(clfile( 7: 8),'(I2.2)') jj
          ! Only Vor, Div, Tem are written out as spectral fields if LREADGPTRAJ
          CALL copy_spa2spec(NSPTRAJ,1,NS1D,TRAJ_BUF,PSPSP,PSP1D,BCKG_SPEC(jj))
          if (FILTERFACTOR==1.0_JPRB .OR. BCKG_SPEC(jj)%nsmax < FILTERRESOL) then
            write(nulout,*)'GREPTRAJ Saving spectral background state in ',clfile,' at step ',istep
            CALL WRITE_SPEC(trim(clfile),BCKG_SPEC(jj),llfirst)
          else
            write(nulout,*)'GREPTRAJ Saving spectral background state in ',clfile,' at step ',istep, &
             & ' spectral filtering applied with fac=',FILTERFACTOR,' and exponent=',FILTEREXPO
            CALL WRITE_SPEC(trim(clfile),BCKG_SPEC(jj),llfirst,PFACTOR=FILTERFACTOR,PEXPO=FILTEREXPO)
          endif
        enddo
      endif

      MIOTRAJMAIN(ISTEP)=ISTEP
      DEALLOCATE(TRAJ_BUF)


    ELSE
      WRITE(NULOUT,*)'GREPTRAJ Warning: Main traj at step,',KSTEP,ISTEP,&
       & 'already written'  
    ENDIF

  ELSE

    IF (LTRAJGP) THEN
      IF(YRDIM%NPROMA /= UBOUND(PGMV,1)) THEN
        WRITE(NULERR,*) YRDIM%NPROMA, UBOUND(PGMV,1)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG FIRST DIM. OF PGMV')
      ENDIF
      IF(YRDIM%NGPBLKS /= UBOUND(PGMV,4)) THEN
        WRITE(NULERR,*) YRDIM%NGPBLKS, UBOUND(PGMV,4)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG FOURTH DIM. OF PGMV')
      ENDIF
      IF(YRDIM%NPROMA /= UBOUND(PGMVS,1)) THEN
        WRITE(NULERR,*) YRDIM%NPROMA, UBOUND(PGMVS,1)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG FIRST DIM. OF PGMVS')
      ENDIF
      IF(YRDIM%NGPBLKS /= UBOUND(PGMVS,3)) THEN
        WRITE(NULERR,*) YRDIM%NGPBLKS, UBOUND(PGMV,3)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG THIRD DIM. OF PGMVS')
      ENDIF
      IF(YRDIM%NPROMA /= UBOUND(PGFL,1)) THEN
        WRITE(NULERR,*) YRDIM%NPROMA, UBOUND(PGFL,1)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG FIRST DIM. OF PGFL')
      ENDIF
      IF(YRDIM%NGPBLKS /= UBOUND(PGFL,4)) THEN
        WRITE(NULERR,*) YRDIM%NGPBLKS, UBOUND(PGFL,4)
        CALL ABOR1('STORE_TRAJ_MAIN:WRONG FOURTH DIM. OF PGFL')
      ENDIF
      CALL GSTATS(1052,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL,JFLD,ZR)
      DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
        ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/YRDIM%NPROMA+1

        IF(.NOT.ASSOCIATED(PTRAJEC%MAIN(IBL)%GMV))&
         & CALL ABOR1('STORE_TRAJ_MAIN:TRAJEC%MAIN%GMV NOT ALLOCATED')  

        ! The loops below explicitly from 1 to ICEND prevent from uninitialized values
        ! from ICEND+1 to NPROMA
        DO JFLD=1,YT5%NDIM
          PTRAJEC%MAIN(IBL)%GMV(1:ICEND,1:YRDIMV%NFLEVG,JFLD)=PGMV(1:ICEND,1:YRDIMV%NFLEVG,JFLD,IBL)
        ENDDO
        DO JFLD=1,YT5%NDIMS
          PTRAJEC%MAIN(IBL)%GMVS(1:ICEND,JFLD)=PGMVS(1:ICEND,JFLD,IBL)
        ENDDO
        DO JFLD=1,YGFL%NDIM5
          PTRAJEC%MAIN(IBL)%GFL(1:ICEND,1:YRDIMV%NFLEVG,JFLD)=PGFL(1:ICEND,1:YRDIMV%NFLEVG,JFLD,IBL)
        ENDDO
        IF (LSPRT) THEN   
          ! TRAJEC%MAIN%GMV must contain Tv if LSPRT=.T.
          ! At this point PGMV contains real temperature, so it deserved to be 
          ! converted to Tv before storing.
          CALL GPRCP(YRDIM%NPROMA,1,ICEND,YRDIMV%NFLEVG,PQ=PGFL(:,:,YQ%MP,IBL),PR=ZR)
          PTRAJEC%MAIN(IBL)%GMV(1:ICEND,1:YRDIMV%NFLEVG,YT5%MT)=ZR(1:ICEND,1:YRDIMV%NFLEVG)* &
           & PTRAJEC%MAIN(IBL)%GMV(1:ICEND,1:YRDIMV%NFLEVG,YT5%MT)/RD
        ENDIF
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1052,1)
      IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ STORE_TRAJ_MAIN GRID istep=',istep
    ENDIF
    IF(.NOT.LTRAJGP .OR. kstep==NSTART) THEN
      CALL copy_spa2spec(NS3D,1,NS1D,PSP3D,PSPSP,PSP1D,ptrajec%spec)
      IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ STORE_TRAJ_MAIN SPEC istep=',istep
    ENDIF
  ENDIF
ENDIF

! ------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_MAIN',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE STORE_TRAJ_MAIN
