SUBROUTINE WEAK_CONSTRAINT

!     Purpose.
!     --------
!       Apply weak constraint.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 19-Aug-2005
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMGMV  , ONLY: GMV, GMVS
USE YOMGFL  , ONLY: GFL
USE YOMCT0  , ONLY: LIFSTRAJ, LIFSMIN
USE YOMVAR  , ONLY: NUPTRA, MUPTRA
USE YOMCT3  , ONLY: NSTEP
USE YOMDIM  , ONLY: NSPEC2, NFLEVL, NPROMA, NGPBLKS, NFLEVG
USE YOMGEM  , ONLY: NGPTOT
USE YOMLUN  , ONLY: NULOUT
USE MODEL_ERROR, ONLY: NTYPE_MODERR, MSTEPERR, SPMODERR, GPMODERR, &
                     & LFGMODERR, SPFGMODERR, GPFGMODERR, &
                     & MERRSP3, MERRSP2, MERRGFL, MERRGMV, MERRGMVS, &
                     & NVE3GP, NVE2GP, NGRBMERRGP, LOVERLAPPING4D, &
                     & NVE3SP, NVE2SP, NGRBMERRSP, NSERR, NPRTMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(GRIDPOINT_FIELD) :: YLGRID
TYPE(SPECTRAL_FIELD) :: YLSPEC
INTEGER(KIND=JPIM) :: ic,jj,jf,jl,jb,jg,ilen
LOGICAL :: LLFG
CHARACTER(LEN=14) :: clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdmoderr.intfb.h"
#include "wrmoderr.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('WEAK_CONSTRAINT: Error NTYPE_MODERR')

ic=MSTEPERR(NSTEP)

IF (ic>0) THEN

! In ifstraj and forecast, GPMODERR(ic) could be allocated
! and deallocated here if memory is an issue for long windows.

! Most of the I/O could be done through normal post-processing
! but one would have to get through the CDCONF/STEPO firewall...

  IF (LIFSTRAJ) THEN
    CALL ALLOCATE_GRID(YLGRID,NVE3GP,NVE2GP,NGRBMERRGP)
    CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)

    IF (NUPTRA>0.OR.LOVERLAPPING4D(ic)) THEN
      LLFG=.true.
!     In trajectory job, x_k is only needed once,
!     compute it here, by reading the FG (if any)...
      clfile(1:14)='spmoderrfgXXYY'
      write(clfile(11:12),'(I2.2)')NUPTRA-1
      write(clfile(13:14),'(I2.2)')ic
      WRITE(NULOUT,*)'WEAK_CONSTRAINT: Reading model error from ',clfile
      CALL RDMODERR(clfile,SPMODERR(ic),GPMODERR(ic))
!     ...and adding the increment if needed.
      IF (NUPTRA>0) THEN
        clfile(1:14)='spmoderrinXXYY'
        write(clfile(11:12),'(I2.2)')NUPTRA-1
        write(clfile(13:14),'(I2.2)')ic
        WRITE(NULOUT,*)'WEAK_CONSTRAINT: Reading model error from ',clfile
        CALL RDMODERR(clfile,YLSPEC,YLGRID)
        CALL SELF_ADD(SPMODERR(ic),YLSPEC)
        CALL SELF_ADD(GPMODERR(ic),YLGRID)
!       CALL something like in RDFPINC for supersaturation check, etc...
      ENDIF
    ELSE
      LLFG=.false.
    ENDIF

  ELSEIF (LIFSMIN) THEN
    LLFG=.true.
    IF (LFGMODERR) THEN
      SPMODERR(ic)=SPFGMODERR(ic)
      GPMODERR(ic)=GPFGMODERR(ic)
    ELSE
      SPMODERR(ic)=0.0_JPRB
      GPMODERR(ic)=0.0_JPRB
    ENDIF

  ELSE ! forecast
    LLFG=.true.
    clfile(1:14)='spmoderror_YYY'
    write(clfile(12:14),'(I3.3)')ic
    write(nulout,*)'WEAK_CONSTRAINT: Reading model error from ',clfile
    CALL RDMODERR(clfile,SPMODERR(ic),GPMODERR(ic))
  ENDIF

! Save M(x_{i-1})
! ---------------
  IF (LIFSTRAJ) THEN
    CALL ABOR1('WEAK_CONSTRAINT: Not ready with SPMODERR')

    DO jf=1,SPMODERR(ic)%NS3D
      jg=MERRSP3(jf)
      DO jj=1,NSPEC2
        DO jl=1,NFLEVL
          YLSPEC%SP3D(jl,jj,jf) = SPA3(jl,jj,jg)
        ENDDO
      ENDDO
    ENDDO

    DO jf=1,SPMODERR(ic)%NS2D
      jg=MERRSP2(jf)
      DO jj=1,NSPEC2
        YLSPEC%SP2D(jj,jf) = SPA2(jj,jg)
      ENDDO
    ENDDO

    DO jb=1,NGPBLKS
      ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

      DO jf=1,GPMODERR(ic)%NG3D
        IF (MERRGMV(jf)>0) THEN
          jg=MERRGMV(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              YLGRID%GP3D(jj,jl,jf,jb) = GMV(jj,jl,jg,jb)
            ENDDO
          ENDDO
        ELSEIF (MERRGFL(jf)>0) THEN
          jg=MERRGFL(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              YLGRID%GP3D(jj,jl,jf,jb) = GFL(jj,jl,jg,jb)
            ENDDO
          ENDDO
        ELSE
          CALL ABOR1('WEAK_CONSTRAINT: Field not found in GMV or GFL')
        ENDIF
      ENDDO

      DO jf=1,GPMODERR(ic)%NG2D
        IF (MERRGMVS(jf)>0) THEN
          jg=MERRGMVS(jf)
          DO jj=1,ilen
            YLGRID%GP2D(jj,jf,jb) = GMVS(jj,jg,jb)
          ENDDO
        ELSE
          CALL ABOR1('WEAK_CONSTRAINT: Field not found in GMVS')
        ENDIF
      ENDDO
    ENDDO
  ENDIF

! Apply weak constraint
! ---------------------
  IF (LLFG) THEN

    DO jf=1,SPMODERR(ic)%NS3D
      jg=MERRSP3(jf)
      DO jj=1,NSPEC2
        DO jl=1,NFLEVL
          SPA3(jl,jj,jg) = SPMODERR(ic)%SP3D(jl,jj,jf)
        ENDDO
      ENDDO
    ENDDO

    DO jf=1,SPMODERR(ic)%NS2D
      jg=MERRSP2(jf)
      DO jj=1,NSPEC2
        SPA2(jj,jg) = SPMODERR(ic)%SP2D(jj,jf)
      ENDDO
    ENDDO

    DO jb=1,NGPBLKS
      ilen=MIN(NPROMA, NGPTOT-(jb-1)*NPROMA)

      DO jf=1,GPMODERR(ic)%NG3D
        IF (MERRGMV(jf)>0) THEN
          jg=MERRGMV(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              GMV(jj,jl,jg,jb) = GPMODERR(ic)%GP3D(jj,jl,jf,jb)
            ENDDO
          ENDDO
        ELSEIF (MERRGFL(jf)>0) THEN
          jg=MERRGFL(jf)
          DO jl=1,NFLEVG
            DO jj=1,ilen
              GFL(jj,jl,jg,jb) = GPMODERR(ic)%GP3D(jj,jl,jf,jb)
            ENDDO
          ENDDO
        ELSE
          CALL ABOR1('WEAK_CONSTRAINT: Field not found in GMV or GFL')
        ENDIF
      ENDDO

      DO jf=1,GPMODERR(ic)%NG2D
        IF (MERRGMVS(jf)>0) THEN
          jg=MERRGMVS(jf)
          DO jj=1,ilen
            GMVS(jj,jg,jb) = GPMODERR(ic)%GP2D(jj,jf,jb)
          ENDDO
        ELSE
          CALL ABOR1('WEAK_CONSTRAINT: Field not found in GMVS')
        ENDIF
      ENDDO
    ENDDO

    IF (NPRTMODERR>=1) &
     & WRITE(NULOUT,*)'WEAK_CONSTRAINT applied, NSTEP, ic=',NSTEP,ic
  ELSE
    IF (NPRTMODERR>=1) &
     & WRITE(NULOUT,*)'WEAK_CONSTRAINT not applied, NSTEP, ic=',NSTEP,ic
  ENDIF

  IF (LIFSTRAJ) THEN
    IF (NUPTRA>0.OR.LOVERLAPPING4D(ic)) THEN
!     Save FG for next min and outer loop (or AN if last outer loop)
      clfile(1:14)='spmoderrfgXXYY'
      write(clfile(11:12),'(I2.2)')NUPTRA
      write(clfile(13:14),'(I2.2)')ic
      IF (NPRTMODERR>=1) WRITE(NULOUT,*)'WEAK_CONSTRAINT: Saving ',clfile
      CALL WRMODERR(clfile,SPMODERR(ic),GPMODERR(ic))

!     Compute and save M(x_{i-1})-x_i
      IF (NUPTRA<MUPTRA) THEN
        CALL SELF_SUB(YLSPEC,SPMODERR(ic))
        CALL SELF_SUB(YLGRID,GPMODERR(ic))

        clfile(1:14)='spmoderrjqXXYY'
        write(clfile(11:12),'(I2.2)')NUPTRA
        write(clfile(13:14),'(I2.2)')ic
        IF (NPRTMODERR>=1) WRITE(NULOUT,*)'WEAK_CONSTRAINT: Saving ',clfile
        CALL WRMODERR(clfile,YLSPEC,YLGRID)
      ENDIF
    ELSE
!     Save FG for next min and outer loop
      clfile(1:14)='spmoderrfgXXYY'
      write(clfile(11:12),'(I2.2)')NUPTRA
      write(clfile(13:14),'(I2.2)')ic
      IF (NPRTMODERR>=1) WRITE(NULOUT,*)'WEAK_CONSTRAINT: Saving ',clfile
      CALL WRMODERR(clfile,YLSPEC,YLGRID)
    ENDIF
    CALL DEALLOCATE_SPEC(YLSPEC)
    CALL DEALLOCATE_GRID(YLGRID)
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('WEAK_CONSTRAINT',1,ZHOOK_HANDLE)
END SUBROUTINE WEAK_CONSTRAINT
