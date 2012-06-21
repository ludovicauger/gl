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
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMCT0 , ONLY: LIFSMIN, NSTART, NSTOP
USE YOMDYN , ONLY: TSTEP
USE YOMLUN , ONLY: NULOUT
USE YOMCVA , ONLY: NVA3SP, NVA3GP, NVA2D
USE YOMGRB , ONLY: NGRBSP2, NGRBSP3, NGRBGP3, NGRBVO, NGRBD, NGRBU, NGRBV
USE YOMVAR , ONLY: LMODERR, NUPTRA
USE YOMRIP , ONLY: NSSSSS
USE YOMCST , ONLY: RPI
USE MODEL_ERROR, ONLY: NSERR, NVE3SP, NVE3GP, NVE2SP, NVE2GP, NVE3D, NVE2D, &
                     & NGRBMERRCV, NGRBMERRSP, NGRBMERRGP, &
                     & SPFGMODERR, GPFGMODERR, SPMODERR, GPMODERR, &
                     & LBGMODERR, SPBGMODERR, GPBGMODERR, &
                     & NTYPE_MODERR, NCOMP_MODERR, SPINIERR, GPINIERR, &
                     & LFGMODERR, LINIERRBG, TAUERR, FACTERR, FACTINI, &
                     & TSTEP_ERR, NPRTMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: ii,jj,jc,itau,istp4dv,istperr
REAL(KIND=JPRB) :: zjj,ztau,ztime,zstep,zz
CHARACTER(LEN=12) :: CLFILE
REAL(KIND=JPRB), ALLOCATABLE :: ZFACT(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdmoderr.intfb.h"
#include "gridpoint_norm.intfb.h"
#include "abor1.intfb.h"

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMODERR',0,ZHOOK_HANDLE)

! In control vector space, fields are always the same as for
! initial condition (see NGRBVAR in SUALCTV).
ALLOCATE(NGRBMERRCV(NVE3D+NVE2D))
ii=0
DO jj=1,NVA3SP
  ii=ii+1
  NGRBMERRCV(ii)=NGRBSP3(jj)
ENDDO
DO jj=1,NVA3GP
  ii=ii+1
  NGRBMERRCV(ii)=NGRBGP3(jj)
ENDDO
DO jj=1,NVA2D
  ii=ii+1
  NGRBMERRCV(ii)=NGRBSP2(jj)
ENDDO
IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: NGRBMERRCV=',NGRBMERRCV
IF (ii/=NVE3D+NVE2D) CALL ABOR1('SUMODERR: Error NGRBMERRCV')

! The following is necessary because model error variables
! are not always kept in the same representation as model
! variables (model bias is one case).

ALLOCATE(NGRBMERRSP(NVE3SP+NVE2SP))
DO jj=1,NVE3SP
  NGRBMERRSP(jj)=NGRBMERRCV(jj)
ENDDO
DO jj=1,NVE2SP
  NGRBMERRSP(NVE3SP+jj)=NGRBMERRCV(NVE3D+jj)
ENDDO
IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: NGRBMERRSP=',NGRBMERRSP

ALLOCATE(NGRBMERRGP(NVE3GP+NVE2GP))
DO jj=1,NVE3GP
  NGRBMERRGP(jj)=NGRBMERRCV(NVE3SP+jj)
ENDDO
DO jj=1,NVE2GP
  NGRBMERRGP(NVE3GP+jj)=NGRBMERRCV(NVE3D+NVE2SP+jj)
ENDDO
IF (NTYPE_MODERR==1) THEN
  WHERE (NGRBMERRGP(:)==NGRBVO) NGRBMERRGP(:)=NGRBU
  WHERE (NGRBMERRGP(:)==NGRBD ) NGRBMERRGP(:)=NGRBV
ENDIF
IF (NPRTMODERR>=1) write(nulout,*)'SUMODERR: NGRBMERRGP=',NGRBMERRGP

IF (LMODERR) THEN
  ALLOCATE(FACTERR(NCOMP_MODERR,NSTART:NSTOP))
  IF (NPRTMODERR>=2) WRITE(NULOUT,*)'SUMODERR: FACTERR allocated'
  zstep=TSTEP/3600.0_JPRB

! Setup coefficients for forcing (cannot be done earlier because need TSTEP)
  SELECT CASE (NTYPE_MODERR)
  CASE(2)
    istp4dv=NSTOP-NSTART
    IF (istp4dv==0) CALL ABOR1('SUMODERR: Cannot do model error in 3D-Var !!!')

    IF (MOD(istp4dv,NCOMP_MODERR)/=0) CALL ABOR1('SUMODERR: Error NCOMP_MODERR')
    IF (NCOMP_MODERR>istp4dv) CALL ABOR1('SUMODERR: NCOMP_MODERR too large')

    istperr=istp4dv/NCOMP_MODERR
    IF (NPRTMODERR>=2) WRITE(NULOUT,*)'SUMODERR: istperr,istp4dv=',istperr,istp4dv

!   Forcing factor inside one interval
    ALLOCATE(ZFACT(istperr))
    itau=NINT(TAUERR/zstep)
    ztau=REAL(itau,JPRB)
    DO jj=1,itau
      zjj=REAL(jj-1,JPRB)
      ZFACT(jj)=zjj/ztau
    ENDDO
    DO jj=itau+1,istperr
      ZFACT(jj)=1.0_JPRB
    ENDDO

!   Allocate arrays
    FACTERR=0.0_JPRB
    IF (LINIERRBG) THEN
      ALLOCATE(FACTINI(NSTART:NSTOP))
      FACTINI(:)=0.0_JPRB
      FACTINI(NSTART)=1.0_JPRB
    ENDIF

!   Set up forcing factors for all intervals
    ii=NSTART
    DO jc=1,NCOMP_MODERR
      DO jj=1,istperr
        FACTERR(jc,ii)=ZFACT(jj)
        ii=ii+1
      ENDDO
    ENDDO
    FACTERR(NCOMP_MODERR,ii)=1.0_JPRB
    IF (ii/=NSTOP) CALL ABOR1('SUMODERR: Error NCOMP_MODERR*istperr')

    IF (itau>0) THEN
      IF (LINIERRBG) THEN
        ii=NSTART
        DO jj=1,istperr
          FACTINI(ii)=1.0_JPRB-ZFACT(jj)
          ii=ii+1
        ENDDO
      ENDIF
      ii=NSTART+istperr
      DO jc=2,NCOMP_MODERR
        DO jj=1,istperr
          FACTERR(jc-1,ii)=1.0_JPRB-ZFACT(jj)
          ii=ii+1
        ENDDO
      ENDDO
    ENDIF

!   Print values
    IF (LINIERRBG.AND.NPRTMODERR>=2) THEN
      WRITE(NULOUT,*)'SUMODERR: FACTINI=',FACTINI(:)
    ENDIF

    DEALLOCATE(ZFACT)

  CASE(3)
    ztime=REAL(NSSSSS,JPRB)/3600.0_JPRB
    ztau=2.0_JPRB*RPI/TAUERR
    DO jj=NSTART,NSTOP
      FACTERR(1,jj)=1.0_JPRB
      FACTERR(2,jj)=COS(ztau*ztime)
      FACTERR(3,jj)=SIN(ztau*ztime)
      ztime=ztime+zstep
    ENDDO
  END SELECT

! Apply model error only when needed
  IF (TSTEP_ERR>0.0_JPRB) THEN
    IF (MOD(TSTEP_ERR,TSTEP)/=0.0_JPRB) &
      & CALL ABOR1('SUMODERR: TSTEP_ERR not a multiple of TSTEP')
    istperr=NINT(TSTEP_ERR/TSTEP)
    zz = REAL(istperr,JPRB) * TSTEP
    IF (zz/=TSTEP_ERR) CALL ABOR1('SUMODERR: TSTEP_ERR not a multiple of TSTEP')
    IF (NPRTMODERR>=2) WRITE(NULOUT,*)'SUMODERR: Forcing every',istperr,'steps.'
    DO jj=NSTART,NSTOP
      ii=jj-NSTART
      IF (MOD(ii,istperr)/=0) FACTERR(:,jj)=0.0_JPRB
    ENDDO
    CALL ABOR1('SUMODERR: TSTEP_ERR>0 not quite ready yet')
  ELSE
    IF (NPRTMODERR>=2) WRITE(NULOUT,*)'SUMODERR: Forcing at every timestep.'
  ENDIF

! Print values
  IF (NPRTMODERR>=1) THEN
    ztime=REAL(NSSSSS,JPRB)/3600.0_JPRB
    DO jj=NSTART,NSTOP
      zjj=MOD(ztime,24.0_JPRB)
      WRITE(NULOUT,'(A,2X,I3,2X,F6.2,A,9(2X,F7.4))') &
       & 'SUMODERR: Step, Time, FACTERR=',jj,zjj,'h',FACTERR(:,jj)
      ztime=ztime+zstep
    ENDDO
  ENDIF

! Allocate model error arrays
  ALLOCATE(SPMODERR(NCOMP_MODERR))
  ALLOCATE(GPMODERR(NCOMP_MODERR))
  DO jj=1,NCOMP_MODERR
    CALL ALLOCATE_SPEC(SPMODERR(jj),NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
    CALL ALLOCATE_GRID(GPMODERR(jj),NVE3GP,NVE2GP,NGRBMERRGP)
  ENDDO
  WRITE(NULOUT,*)'SUMODERR: SPMODERR, GPMODERR  allocated'
  IF (NPRTMODERR>=1) THEN
    WRITE(NULOUT,*)'SUMODERR: SPMODERR 3D,2D,2G=', &
                 & SPMODERR(1)%NS3D,SPMODERR(1)%NS2D,SPMODERR(1)%NS2G
    WRITE(NULOUT,*)'SUMODERR: GPMODERR 3D,2D=', &
                 & GPMODERR(1)%NG3D,GPMODERR(1)%NG2D
  ENDIF

! Setup for minimisation
  IF (LIFSMIN) THEN

!   Background model error if needed
    IF (LBGMODERR) THEN
      ALLOCATE(SPBGMODERR(NCOMP_MODERR))
      ALLOCATE(GPBGMODERR(NCOMP_MODERR))
      DO jj=1,NCOMP_MODERR
        CALL ALLOCATE_SPEC(SPBGMODERR(jj),NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
        CALL ALLOCATE_GRID(GPBGMODERR(jj),NVE3GP,NVE2GP,NGRBMERRGP)
      ENDDO
      WRITE(NULOUT,*)'SUMODERR: SPBGMODERR, GPBGMODERR  allocated'
      DO jj=1,NCOMP_MODERR
        CLFILE(1:12)='spmoderrbgYY'
        WRITE(CLFILE(11:12),'(I2.2)')jj
        WRITE(NULOUT,*)'SUMODERR: Reading background from ',CLFILE
        CALL RDMODERR(CLFILE,SPBGMODERR(jj),GPBGMODERR(jj))
      ENDDO
    ENDIF

!   First guess model error
    ALLOCATE(SPFGMODERR(NCOMP_MODERR))
    ALLOCATE(GPFGMODERR(NCOMP_MODERR))
    DO jj=1,NCOMP_MODERR
      CALL ALLOCATE_SPEC(SPFGMODERR(jj),NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
      CALL ALLOCATE_GRID(GPFGMODERR(jj),NVE3GP,NVE2GP,NGRBMERRGP)
    ENDDO
    WRITE(NULOUT,*)'SUMODERR: SPFGMODERR, GPFGMODERR  allocated'

    IF (NUPTRA==0) THEN
      IF (LFGMODERR) THEN
        IF (LBGMODERR) THEN
          WRITE(NULOUT,*)'SUMODERR: Get first guess from background.'
          DO jj=1,NCOMP_MODERR
            SPFGMODERR(jj)=SPBGMODERR(jj)
            GPFGMODERR(jj)=GPBGMODERR(jj)
          ENDDO
        ELSE
          DO jj=1,NCOMP_MODERR
            CLFILE(1:12)='spmoderrbgYY'
            WRITE(CLFILE(11:12),'(I2.2)')jj
            WRITE(NULOUT,*)'SUMODERR: Reading first guess from ',CLFILE
            CALL RDMODERR(CLFILE,SPFGMODERR(jj),GPFGMODERR(jj))
          ENDDO
        ENDIF
      ELSE
        WRITE(NULOUT,*)'SUMODERR: First guess set to zero.'
        DO jj=1,NCOMP_MODERR
          SPFGMODERR(jj)=0.0_JPRB
          GPFGMODERR(jj)=0.0_JPRB
        ENDDO
      ENDIF
    ELSE
      DO jj=1,NCOMP_MODERR
        CLFILE(1:12)='spmoderrXXYY'
        WRITE(CLFILE( 9:10),'(I2.2)')NUPTRA-1
        WRITE(CLFILE(11:12),'(I2.2)')jj
        WRITE(NULOUT,*)'SUMODERR: Reading first guess from ',CLFILE
        CALL RDMODERR(CLFILE,SPFGMODERR(jj),GPFGMODERR(jj))
      ENDDO
    ENDIF
  ENDIF

! Setup initial value if needed
  IF (LINIERRBG) THEN
    CALL ALLOCATE_SPEC(SPINIERR,NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
    CALL ALLOCATE_GRID(GPINIERR,NVE3GP,NVE2GP,NGRBMERRGP)
    IF (NPRTMODERR>=1) WRITE(NULOUT,*)'SUMODERR: SPINIERR, GPINIERR  allocated'

!   Initial value for current cycle is end value from previous cycle
    IF (LIFSMIN.AND.NUPTRA==0) THEN
      SPINIERR=SPFGMODERR(NCOMP_MODERR)
      GPINIERR=GPFGMODERR(NCOMP_MODERR)
    ELSE
      CLFILE(1:12)='spmoderrbgYY'
      WRITE(CLFILE(11:12),'(I2.2)')NCOMP_MODERR
      WRITE(NULOUT,*)'SUMODERR: Reading initial model error from ',CLFILE
      CALL RDMODERR(CLFILE,SPINIERR,GPINIERR)
    ENDIF

    IF (NPRTMODERR>=2) THEN
      WRITE(NULOUT,*)'SUMODERR: Norms Initial Model Error'
      CALL SPECTRAL_NORM_LEVS(SPINIERR,'SPINIERR')
      CALL GRIDPOINT_NORM(GPINIERR,'GPINIERR')
    ENDIF
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('SUMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SUMODERR
