SUBROUTINE SUMODERR

!     Purpose.
!     --------
!       Initialise control of model error term in 4D-Var.
!
!     Author.
!     -------
!       Yannick Tremolet
!
!     Modifications.
!     --------------
!       Original : 03-01-17
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Complete rewrite
!        Y.Tremolet    26-Jul-2004 Rewrite again
! ---------------------------------------------------------------------

USE PARKIND1,ONLY: JPRB, JPIM
USE YOMHOOK, ONLY: LHOOK, DR_HOOK
USE YOMCT0 , ONLY: LIFSMIN, LIFSTRAJ, NSTART, NSTOP
USE YOMDYN , ONLY: TSTEP
USE YOMLUN , ONLY: NULOUT
USE YOMGRB , ONLY: NGRBVO, NGRBD, NGRBU, NGRBV, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE YOMVAR , ONLY: LMODERR, NUPTRA
USE YOMRIP , ONLY: NSSSSS
USE YOMCST , ONLY: RPI
USE YOM_YGFL,ONLY: YO3, YGFLC, YGFL
USE YOMGMV , ONLY: YT0, YT1
USE GOMS   , ONLY: YGOMV, MGOMGFL, NGOMGFL
USE YOMDIM , ONLY: NFLEVG
USE MODEL_ERROR, ONLY: NSERR, NVE3D, NVE2D, NGRBMERRSP, NGRBMERRGP, &
                     & SPMODERR, GPMODERR, GPBGMODERR, GPFGMODERR, &
                     & NTYPE_MODERR, NCOMP_MODERR, NSTEP_MODERR, NDIM_MODERR, &
                     & WEAK4D_INTERV, FACTERR, TSTEP_ERR, LSCALERR, &
                     & NPRTMODERR, MERRGFL, MERRGMV, MERRGMVS, MERROBS, &
                     & LBGMODERR, LMODERR_PERIODIC, MSTEPERR, LOVERLAPPING4D
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: ii,jj,jc,istp4dv,istperr,jf
INTEGER(KIND=JPIM) :: IOBU, IOBV, IOBT, IOBGFL, IOBSP
REAL(KIND=JPRB) :: zjj,ztau,ztime,zstep
CHARACTER(LEN=14) :: clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdmoderr.intfb.h"
#include "abor1.intfb.h"

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMODERR',0,ZHOOK_HANDLE)

IF (LMODERR) THEN
! All this should be controlled by namelist in the future...
  NVE2D=1
  NVE3D=4
  IF (YO3%LACTIVE) NVE3D=NVE3D+1
  ALLOCATE(NGRBMERRSP(NVE3D+NVE2D))

  NGRBMERRSP(1) = NGRBVO
  NGRBMERRSP(2) = NGRBD
  NGRBMERRSP(3) = NGRBT
  NGRBMERRSP(4) = NGRBQ
  IF (YO3%LACTIVE) THEN
    NGRBMERRSP(5) = NGRBO3
    NGRBMERRSP(6) = NGRBLNSP
  ELSE
    NGRBMERRSP(5) = NGRBLNSP
  ENDIF
  IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: NGRBMERRSP=',NGRBMERRSP

  ALLOCATE(NGRBMERRGP(NVE3D+NVE2D))
  NGRBMERRGP = NGRBMERRSP
  WHERE (NGRBMERRGP(:)==NGRBVO) NGRBMERRGP(:)=NGRBU
  WHERE (NGRBMERRGP(:)==NGRBD ) NGRBMERRGP(:)=NGRBV
  IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: NGRBMERRGP=',NGRBMERRGP

  istp4dv=NSTOP-NSTART
  IF (istp4dv<=1) CALL ABOR1('SUMODERR: Cannot do model error in 3D-Var !!!')
  LSCALERR=.false.

  SELECT CASE (NTYPE_MODERR)

! Setup "full state" model error
! ------------------------------
  CASE(1)
    ALLOCATE(MSTEPERR(NSTART:NSTOP))
    MSTEPERR(:)=-999

    IF (LIFSMIN.OR.LIFSTRAJ) THEN
      zstep=WEAK4D_INTERV*3600.0_JPRB
      IF (zstep<TSTEP) CALL ABOR1('SUMODERR: WEAK4D_INTERV too short')
      istperr=NINT(zstep/TSTEP)
      IF (MOD(istp4dv,istperr)/=0) CALL ABOR1('SUMODERR: Error WEAK4D_INTERV')
      NSTEP_MODERR=istp4dv/istperr-1  ! first one is initial condition
      IF (NSTEP_MODERR<1) CALL ABOR1('SUMODERR: WEAK4D_INTERV too long')
      NCOMP_MODERR=1
      NDIM_MODERR=NSTEP_MODERR

      ii=NSTART
      DO jc=1,NSTEP_MODERR
        ii=ii+istperr
        MSTEPERR(ii)=jc
      ENDDO

!     Print values
      IF (NPRTMODERR>=1) THEN
        zstep=TSTEP/3600.0_JPRB
        ztime=REAL(NSSSSS,JPRB)/3600.0_JPRB
        DO jj=NSTART,NSTOP
          zjj=MOD(ztime,24.0_JPRB)
          WRITE(NULOUT,'(A,2X,I3,2X,F6.2,A,2X,I4)') &
           & 'SUMODERR: Step, Time, MSTEPERR=',jj,zjj,'h',MSTEPERR(jj)
          ztime=ztime+zstep
        ENDDO
      ENDIF
    ELSE
      NCOMP_MODERR=1
      NSTEP_MODERR=1
      NDIM_MODERR=1
      MSTEPERR(NSTART)=1
    ENDIF

    ALLOCATE(LOVERLAPPING4D(NSTEP_MODERR))
    LOVERLAPPING4D(:)=.false.

    IF (LBGMODERR) CALL ABOR1('SUMODERR: No BG for weak constraint')
!   CALL ABOR1('SUMODERR: Model error type 1 not ready')

! Setup model error forcing
! -------------------------
  CASE(2)
    IF (LMODERR_PERIODIC) THEN
      NCOMP_MODERR=3
      NSTEP_MODERR=1
      NDIM_MODERR=NCOMP_MODERR

      ALLOCATE(FACTERR(NCOMP_MODERR,NSTART:NSTOP))
      zstep=TSTEP/3600.0_JPRB
      ztime=REAL(NSSSSS,JPRB)/3600.0_JPRB
      ztau=2.0_JPRB*RPI/24.0_JPRB
      DO jj=NSTART,NSTOP
        FACTERR(1,jj)=1.0_JPRB
        FACTERR(2,jj)=COS(ztau*ztime)
        FACTERR(3,jj)=SIN(ztau*ztime)
        ztime=ztime+zstep
      ENDDO
    ELSE
      IF (WEAK4D_INTERV>0.0_JPRB) THEN
        zstep=WEAK4D_INTERV*3600.0_JPRB
        istperr=NINT(zstep/TSTEP)
        IF (zstep<TSTEP    ) CALL ABOR1('SUMODERR: WEAK4D_INTERV too short')
        IF (istperr>istp4dv) CALL ABOR1('SUMODERR: WEAK4D_INTERV too long')
        IF (MOD(istp4dv,istperr)/=0) CALL ABOR1('SUMODERR: Error WEAK4D_INTERV')
        NSTEP_MODERR=istp4dv/istperr
      ELSE
        istperr=istp4dv
        NSTEP_MODERR=1
      ENDIF
      NCOMP_MODERR=1
      NDIM_MODERR=NSTEP_MODERR

      ALLOCATE(FACTERR(NSTEP_MODERR,NSTART:NSTOP))
      FACTERR(:,:)=0.0_JPRB
      ii=NSTART
      DO jc=1,NSTEP_MODERR
        DO jj=1,istperr
          FACTERR(jc,ii)=1.0_JPRB
          ii=ii+1
        ENDDO
      ENDDO
      IF (ii/=NSTOP) CALL ABOR1('SUMODERR: Error NSTEP_MODERR*istperr')
    ENDIF

!   Apply model error only when needed
    IF (TSTEP_ERR>0.0_JPRB) THEN
      IF (MOD(TSTEP_ERR,TSTEP)/=0.0_JPRB) &
        & CALL ABOR1('SUMODERR: TSTEP_ERR not a multiple of TSTEP')
      istperr=NINT(TSTEP_ERR/TSTEP)
      DO jj=NSTART,NSTOP-1
        ii=jj-NSTART+1
        IF (MOD(ii,istperr)/=0) THEN
          FACTERR(:,jj)=0.0_JPRB
        ENDIF
      ENDDO
      FACTERR(:,NSTOP)=0.0_JPRB ! Should never get there anyway...
    ENDIF

!   Print values
    IF (NPRTMODERR>=1) THEN
      zstep=TSTEP/3600.0_JPRB
      ztime=REAL(NSSSSS,JPRB)/3600.0_JPRB
      DO jj=NSTART,NSTOP
        zjj=MOD(ztime,24.0_JPRB)
        WRITE(NULOUT,'(A,2X,I3,2X,F6.2,A,3(2X,F7.4))') &
         & 'SUMODERR: Step, Time, FACTERR=',jj,zjj,'h',FACTERR(:,jj)
        ztime=ztime+zstep
      ENDDO
    ENDIF

    IF (NINT(TSTEP_ERR)/=3600) LSCALERR=.true.
    IF (NPRTMODERR>=1) WRITE(NULOUT,*)'SUMODERR: LSCALERR=',LSCALERR

! Setup model bias
! ----------------
  CASE(3)
    NCOMP_MODERR=1
    NSTEP_MODERR=1
    NDIM_MODERR=1

  END SELECT

  WRITE(NULOUT,*)'SUMODERR: NTYPE_MODERR=',NTYPE_MODERR
  WRITE(NULOUT,*)'SUMODERR: NCOMP_MODERR=',NCOMP_MODERR
  WRITE(NULOUT,*)'SUMODERR: NSTEP_MODERR=',NSTEP_MODERR
  WRITE(NULOUT,*)'SUMODERR: NDIM_MODERR =',NDIM_MODERR
  WRITE(NULOUT,*)'SUMODERR: WEAK4D_INTERV=',WEAK4D_INTERV

! Allocate model error arrays
! ---------------------------
  CALL ALLOCATE_SPEC(SPMODERR,NSERR,0,NVE3D,NVE2D,0,NGRBMERRSP)
  ALLOCATE(GPMODERR(NDIM_MODERR))
  DO jj=1,NDIM_MODERR
    CALL ALLOCATE_GRID(GPMODERR(jj),NVE3D,NVE2D,NGRBMERRGP)
  ENDDO
  WRITE(NULOUT,*)'SUMODERR: SPMODERR, GPMODERR  allocated'
  IF (NPRTMODERR>=1) THEN
    WRITE(NULOUT,*)'SUMODERR: SPMODERR 3D,2D,2G=', &
                 & SPMODERR%NS3D,SPMODERR%NS2D,SPMODERR%NS2G
    WRITE(NULOUT,*)'SUMODERR: GPMODERR 3D,2D=', &
                 & GPMODERR(1)%NG3D,GPMODERR(1)%NG2D
  ENDIF

! Setup for minimisation
  IF (LIFSMIN) THEN

!   Background model error if needed
    IF (LBGMODERR) THEN
      ALLOCATE(GPBGMODERR(NDIM_MODERR))
      DO jj=1,NDIM_MODERR
        CALL ALLOCATE_GRID(GPBGMODERR(jj),NVE3D,NVE2D,NGRBMERRGP)
      ENDDO
      WRITE(NULOUT,*)'SUMODERR: GPBGMODERR allocated'
      DO jj=1,NDIM_MODERR
        clfile(1:14)='spmoderr_bg_YY'
        WRITE(clfile(13:14),'(I2.2)')jj
        WRITE(NULOUT,*)'SUMODERR: Reading background from ',clfile
        CALL RDMODERR(clfile,GPBGMODERR(jj))
      ENDDO
    ENDIF

!   First guess model error
    ALLOCATE(GPFGMODERR(NDIM_MODERR))
    DO jj=1,NDIM_MODERR
      CALL ALLOCATE_GRID(GPFGMODERR(jj),NVE3D,NVE2D,NGRBMERRGP)
    ENDDO
    WRITE(NULOUT,*)'SUMODERR: GPFGMODERR allocated'

    IF (LBGMODERR.AND.NUPTRA==0) THEN
      WRITE(NULOUT,*)'SUMODERR: Get first guess from background.'
      DO jj=1,NDIM_MODERR
        GPFGMODERR(jj)=GPBGMODERR(jj)
      ENDDO
    ELSE
      DO jj=1,NDIM_MODERR
        clfile(1:14)='spmoderrfgXXYY'
        WRITE(clfile(11:12),'(I2.2)')NUPTRA
        WRITE(clfile(13:14),'(I2.2)')jj
        WRITE(NULOUT,*)'SUMODERR: Reading first guess from ',clfile
        CALL RDMODERR(clfile,GPFGMODERR(jj))
      ENDDO
    ENDIF
  ENDIF

! Pointers into GFL/GMV arrays
! ----------------------------
  SELECT CASE (NTYPE_MODERR)

  CASE(1)
    ALLOCATE(MERRGFL(NVE3D))
    ALLOCATE(MERRGMV(NVE3D))
    MERRGFL(:)=-999
    MERRGMV(:)=-999
    DO jf=1,NVE3D
      IF (GPMODERR(1)%NGRIB3(jf)==NGRBU) THEN
        MERRGMV(jf)=YT0%MU
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBV) THEN
        MERRGMV(jf)=YT0%MV
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBT) THEN
        MERRGMV(jf)=YT0%MT
      ELSE
        ii=0
        DO WHILE (ii<YGFL%NUMFLDS .AND. MERRGFL(jf)<0)
          ii=ii+1
          IF (GPMODERR(1)%NGRIB3(jf)==YGFLC(ii)%IGRBCODE) &
            & MERRGFL(jf)=YGFLC(ii)%MP
        ENDDO
      ENDIF
    ENDDO
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGMV=',MERRGMV
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGFL=',MERRGFL
    DO jf=1,NVE3D
      IF (MERRGFL(jf)*MERRGMV(jf)>=0) CALL ABOR1('SUMODERR: Error MERRGFL/GMV')
    ENDDO

    ALLOCATE(MERRGMVS(NVE2D))
    MERRGMVS(:)=-999
    DO jf=1,NVE2D
      IF (GPMODERR(1)%NGRIB2(jf)==NGRBLNSP) MERRGMVS(jf)=YT0%MSP
    ENDDO
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGMVS=',MERRGMVS
    IF (ANY(MERRGMVS(:)==-999)) CALL ABOR1('SUMODERR: Error MERRGMVS')

  CASE(2)
    ALLOCATE(MERRGFL(NVE3D))
    ALLOCATE(MERRGMV(NVE3D))
    MERRGFL(:)=-999
    MERRGMV(:)=-999
    DO jf=1,NVE3D
      IF (GPMODERR(1)%NGRIB3(jf)==NGRBU) THEN
        MERRGMV(jf)=YT1%MU
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBV) THEN
        MERRGMV(jf)=YT1%MV
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBT) THEN
        MERRGMV(jf)=YT1%MT
      ELSE
        ii=0
        DO WHILE (ii<YGFL%NUMFLDS .AND. MERRGFL(jf)<0)
          ii=ii+1
          IF (GPMODERR(1)%NGRIB3(jf)==YGFLC(ii)%IGRBCODE) &
            & MERRGFL(jf)=YGFLC(ii)%MP1
        ENDDO
      ENDIF
    ENDDO
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGMV=',MERRGMV
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGFL=',MERRGFL
    DO jf=1,NVE3D
      IF (MERRGFL(jf)*MERRGMV(jf)>=0) CALL ABOR1('SUMODERR: Error MERRGFL/GMV')
    ENDDO

    ALLOCATE(MERRGMVS(NVE2D))
    MERRGMVS(:)=-999
    DO jf=1,NVE2D
      IF (GPMODERR(1)%NGRIB2(jf)==NGRBLNSP) MERRGMVS(jf)=YT1%MSP
    ENDDO
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERRGMVS=',MERRGMVS
    IF (ANY(MERRGMVS(:)==-999)) CALL ABOR1('SUMODERR: Error MERRGMVS')

  CASE(3)
!   The following indices are hard-coded in COBS* subroutines.
!   Should be made more flexible in the future...
    IOBU  = 1
    IOBV  = IOBU   + NFLEVG
    IOBT  = IOBV   + NFLEVG
    IOBGFL= IOBT   + NFLEVG
    IOBSP = IOBGFL + NFLEVG*NGOMGFL

    ALLOCATE(MERROBS(NVE3D+NVE2D))
    MERROBS(:)=-999
    DO jf=1,NVE3D
      IF     (GPMODERR(1)%NGRIB3(jf)==NGRBU) THEN
        MERROBS(jf)=IOBU
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBV) THEN
        MERROBS(jf)=IOBV
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBT) THEN
        MERROBS(jf)=IOBT
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBQ) THEN
        MERROBS(jf)=IOBGFL+ (MGOMGFL(YGOMV%MQ) -1)*NFLEVG
      ELSEIF (GPMODERR(1)%NGRIB3(jf)==NGRBO3) THEN
        MERROBS(jf)=IOBGFL+ (MGOMGFL(YGOMV%MO3)-1)*NFLEVG
      ENDIF
    ENDDO
    DO jf=1,NVE2D
      IF (GPMODERR(1)%NGRIB2(jf)==NGRBLNSP) MERROBS(NVE3D+jf)=IOBSP
    ENDDO
    IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: MERROBS=',MERROBS
    IF (ANY(MERROBS(:)==-999)) CALL ABOR1('SUMODERR: Error MERROBS')

  END SELECT
ENDIF

IF (LHOOK) CALL DR_HOOK('SUMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SUMODERR
