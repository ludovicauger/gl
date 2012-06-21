SUBROUTINE suvarbc
!-----------------------------------------------------------------------
!   SUVARBC - Set up variational bias correction of observations
!
!   Purpose. 
!   --------
!   Definition of bias groups and bias models; cycling of bias parameters
!   and group definitions; setup of change-of-variable routines for the
!   bias parameter section of the control vector.
!
!   Interface.
!   ----------
!   CALL SUVARBC ()
!
!   Implicit input:  
!      yvarbc
!      other contents of MODULE yomvarbc
!      NAMELIST namvarbc
!
!   Implicit output: 
!      yvarbc
!
!   Externals.
!   ----------
!   DSYTRD, DSTEQR from LAPACK
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomct0  , ONLY : nconf
USE yomancs , ONLY : rmdi 
USE yomlun  , ONLY : nulout, nulerr, nulnam
USE yomvar  , ONLY : nuptra
USE yomtvrad, ONLY : mxsensor, &
                   & msensor_HIRS, msensor_MSU, msensor_SSU, &
                   & msensor_AMSUA, msensor_AMSUB, msensor_SSMI, &
                   & msensor_METEOSAT, msensor_GOESIMG, msensor_AIRS, &
                   & airschan  
USE yomvarbc, ONLY : yvarbc, nobgroup, nobparam, &
                   & mxngroup, mxnpred, mxnparam, &
                   & predxcnt, predmean, predxcov, &
                   & lbc_rad1c, lbc_pred_rad1c, &
                   & lbc_HIRS, lbc_MSU, lbc_SSU, &
                   & lbc_AMSUA, lbc_AMSUB, lbc_SSMI, &
                   & lbc_METEOSAT, lbc_GOESIMG, lbc_AIRS, &
                   & lcoldstart, ncs_config, lbgconstr, nbg_rad1c, &
                   & nbg_HIRS, nbg_MSU, nbg_SSU, &
                   & nbg_AMSUA, nbg_AMSUB, nbg_SSMI, &
                   & nbg_METEOSAT, nbg_GOESIMG, nbg_AIRS
USE yomdb
USE mpl_module

IMPLICIT NONE

LOGICAL         :: lltraj, llmin
REAL(KIND=JPRB) :: zhook_handle

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "prvarbc.intfb.h"
#include "rdvarbc.intfb.h"

#include "namvarbc.h"
#include "openmp_obs.h"

IF (lhook) CALL dr_hook('SUVARBC',0,zhook_handle)

WRITE(nulout,'(/,a)') 'SUVARBC: Setting up variational bias correction'

lltraj = (iabs(nconf/100)==0)
llmin  = (iabs(nconf/100)==1)

! Allocate table for administration of bias groups
! ------------------------------------------------
ALLOCATE(yvarbc(mxngroup))

! Load table with cycled group definitions and parameter info
! -----------------------------------------------------------
CALL rdvarbc('VARBC.cycle',yvarbc,nobgroup,nobparam,mxngroup)

IF (lltraj) THEN

! Add/delete groups based on namelist parameters and data present
! ---------------------------------------------------------------
  IF (nuptra==0) CALL suvarbc_groups

! Update parameters
! -----------------
  CALL suvarbc_update

! Reset predictor statistics
! --------------------------
  CALL suvarbc_predstat

! Print the table
! ---------------
  CALL prvarbc(1)
 
ELSEIF (llmin) THEN

! Set up for minimization
! -----------------------
  CALL suvarbc_min

! Print the table
! ---------------
  CALL prvarbc(2)

ENDIF

IF (lhook) CALL dr_hook('SUVARBC',1,zhook_handle)

! ========
CONTAINS
! ========

!-----------------------------------------------------------------------------
SUBROUTINE suvarbc_groups

INTEGER(KIND=JPIM) :: bufrid, sensor, channl, predcs, nparam
INTEGER(KIND=JPIM) :: j, jg, jp, ig, ip, ing, iret, info, ic, inc
REAL(KIND=JPRB)    :: zinfo
LOGICAL            :: llkeep, llfound
INTEGER(KIND=JPIM) :: jgkeep(mxngroup)
REAL(KIND=JPRB)    :: zhook_handle

INTEGER(KIND=JPIM), ALLOCATABLE :: isbcomb(:,:)

IF (lhook) CALL dr_hook('SUVARBC_GROUPS',0,zhook_handle)

WRITE(nulout,'(/,a)') 'SUVARBC: Defining bias groups'

! default switches by sensor:
! --------------------------
lbc_HIRS     = .true.    
lbc_MSU      = .true.
lbc_SSU      = .true.
lbc_AMSUA    = .true.
lbc_AMSUB    = .true.
lbc_SSMI     = .true.
lbc_METEOSAT = .true.
lbc_GOESIMG  = .true.
lbc_AIRS     = .true.

! default predictor switches:
! --------------------------
lbc_pred_rad1c(:,:,:) = .false.
lbc_pred_rad1c(msensor_HIRS    , 1:15, (/0,1,2,3,4  /)) = .true.
lbc_pred_rad1c(msensor_MSU     , 1:4 , (/0,1,2,3,4  /)) = .true.
lbc_pred_rad1c(msensor_SSU     , 1   , (/0,1,2,3,4  /)) = .true.
lbc_pred_rad1c(msensor_AMSUA   , 4:14, (/0,1,2,3,4  /)) = .true.
lbc_pred_rad1c(msensor_AMSUB   , 2:5 , (/0,1,2,3,4  /)) = .true.
lbc_pred_rad1c(msensor_SSMI    , 1:7 , (/0,    3,4,7/)) = .true.
lbc_pred_rad1c(msensor_METEOSAT, 1   , (/0,1,2,  4  /)) = .true.
lbc_pred_rad1c(msensor_GOESIMG , 2   , (/0,1,2,  4  /)) = .true.
lbc_pred_rad1c(msensor_AIRS    , (/airschan/), 0      ) = .true.

! default cold-start configuration:
! --------------------------------
lcoldstart = .false.  ! do not force a cold-start on all parameters
ncs_config = 1        ! use off-line predictor coefficients when available 

! switch on/off by sensor:
! -----------------------
WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for LCOLDSTART, NCS_CONFIG, LBC_[sensor]'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

lbc_rad1c(:,:) = .false.
DO j = 1, SIZE(lbc_rad1c,2)
  lbc_rad1c(msensor_HIRS,    j) = lbc_HIRS     .AND. &
   & ANY(lbc_pred_rad1c(msensor_HIRS,    j,:))  
  lbc_rad1c(msensor_MSU,     j) = lbc_MSU      .AND. &
   & ANY(lbc_pred_rad1c(msensor_MSU,     j,:))  
  lbc_rad1c(msensor_SSU,     j) = lbc_SSU      .AND. &
   & ANY(lbc_pred_rad1c(msensor_SSU,     j,:))  
  lbc_rad1c(msensor_AMSUA,   j) = lbc_AMSUA    .AND. &
   & ANY(lbc_pred_rad1c(msensor_AMSUA,   j,:))  
  lbc_rad1c(msensor_AMSUB,   j) = lbc_AMSUB    .AND. &
   & ANY(lbc_pred_rad1c(msensor_AMSUB,   j,:))  
  lbc_rad1c(msensor_SSMI,    j) = lbc_SSMI     .AND. &
   & ANY(lbc_pred_rad1c(msensor_SSMI,    j,:))  
  lbc_rad1c(msensor_METEOSAT,j) = lbc_METEOSAT .AND. &
   & ANY(lbc_pred_rad1c(msensor_METEOSAT,j,:))  
  lbc_rad1c(msensor_GOESIMG, j) = lbc_GOESIMG  .AND. &
   & ANY(lbc_pred_rad1c(msensor_GOESIMG, j,:))  
  lbc_rad1c(msensor_AIRS,    j) = lbc_AIRS     .AND. &
   & ANY(lbc_pred_rad1c(msensor_AIRS,    j,:))  
ENDDO

! switch on/off individual sensor/channel/predictor combinations:
! --------------------------------------------------------------
WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for LBC_RAD1C'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! Ignore the cycled table if LBC_coldstart (force a cold start)
! -------------------------------------------------------------
IF (lcoldstart) THEN
  nobgroup = 0
  nobparam = 0
  WRITE(nulout,'(a)') &
   & 'SUVARBC: Ignoring any cycled bias information - forcing a cold start'
ENDIF

! Delete any groups from the cycled varbc table that are
! not consistent with the current bias group definitions
! ------------------------------------------------------
IF (nobgroup>0) THEN

  WRITE(nulout,'(a)') 'SUVARBC: Checking cycled bias group table'
   
  ig = 0
  DO jg = 1, nobgroup
    sensor = yvarbc(jg)%sensor
    channl = yvarbc(jg)%channl
    nparam = yvarbc(jg)%nparam
    llkeep = lbc_rad1c(sensor,channl) .AND. &
           & nparam==COUNT(lbc_pred_rad1c(sensor,channl,:))  
    IF (llkeep) THEN ! must have all the right predictors
      DO ip = 1, nparam
        predcs = yvarbc(jg)%predcs(ip)
        llkeep = llkeep .AND. lbc_pred_rad1c(sensor,channl,predcs)
      ENDDO
    ENDIF
    IF (llkeep) THEN
      ig = ig + 1
      jgkeep(ig) = jg
    ELSE
      WRITE(nulout,'(a,i4)') 'SUVARBC: Deleting group ', jg
    ENDIF
  ENDDO
  ing = ig

! If there are any groups to delete, then push the table entries

  IF (ing/=nobgroup) THEN
    nobgroup = 0
    nobparam = 0
    DO ig = 1, ing
      jg = jgkeep(ig)
      nparam = yvarbc(jg)%nparam
      IF (ig/=jg) THEN
        yvarbc(ig)%sensor = yvarbc(jg)%sensor
        yvarbc(ig)%bufrid = yvarbc(jg)%bufrid
        yvarbc(ig)%channl = yvarbc(jg)%channl
        yvarbc(ig)%ncount = yvarbc(jg)%ncount
        IF (nparam/=yvarbc(ig)%nparam) THEN
          DEALLOCATE(yvarbc(ig)%predcs) 
          DEALLOCATE(yvarbc(ig)%params) 
          DEALLOCATE(yvarbc(ig)%param0) 
          DEALLOCATE(yvarbc(ig)%param5) 
          yvarbc(ig)%nparam = nparam
          ALLOCATE(yvarbc(ig)%predcs(nparam))
          ALLOCATE(yvarbc(ig)%params(nparam))
          ALLOCATE(yvarbc(ig)%param0(nparam))
          ALLOCATE(yvarbc(ig)%param5(nparam))
        ENDIF
        yvarbc(ig)%predcs = yvarbc(jg)%predcs
        yvarbc(ig)%params = yvarbc(jg)%params
        yvarbc(ig)%param0 = yvarbc(jg)%params
      ENDIF
      nobgroup = nobgroup + 1
      nobparam = nobparam + nparam
    ENDDO
  ENDIF

  WRITE(nulout,'(a,i4,a,i5,a)') &
   & 'SUVARBC: Retaining ', nobgroup, ' groups with ', &
   &                          nobparam, ' parameters'  

ENDIF

! Check the ODB with current bias group definitions to 
! see if any additional groups need to be defined
! ----------------------------------------------------
WRITE(nulout,'(a)') &
 &   'SUVARBC: Checking ODB for available sensor/bufrid combinations'

!    get list of sensor/bufrid combinations in ODB
!    ---------------------------------------------
CALL getdb('GETSATID', 0, iret, info, 0, zinfo, 0, &
          & -1, -1, -1, -1, -1, -1)  

! MOBSU(:,MDB_SATID_AT_SAT) contains bufrid
! MOBSU(:,MDBSSIA) contains sensor

ALLOCATE(isbcomb(SIZE(MOBSU,1),2))

ic = 0
DO sensor = 0, MXSENSOR ! For each sensor, ..
  bufrid = -1
  DO j = 1, SIZE(MOBSU,1) ! .. find all bufrid's
    IF (MOBSU(j,MDBSSIA         )/=sensor) CYCLE
    IF (MOBSU(j,MDB_SATID_AT_SAT)==bufrid) CYCLE ! duplicate
    bufrid = MOBSU(j,MDB_SATID_AT_SAT)
    ic = ic + 1
    isbcomb(ic,1) = sensor
    isbcomb(ic,2) = bufrid
  ENDDO 
ENDDO
inc = ic

CALL putdb('GETSATID', 0, iret, info, 0, zinfo, 0)

jg = nobgroup
DO ic = 1, inc ! loop over sensor/bufrid combinations
  sensor = isbcomb(ic,1)
  bufrid = isbcomb(ic,2)
  IF (.NOT. ANY(lbc_rad1c(sensor,:))) CYCLE
  DO channl = 1, SIZE(lbc_rad1c,2)
    IF (.NOT. lbc_rad1c(sensor,channl)) CYCLE

    llfound = .false.
    DO ig = 1, nobgroup
      IF (yvarbc(ig)%bufrid==bufrid .AND. &
        & yvarbc(ig)%sensor==sensor .AND. &
        & yvarbc(ig)%channl==channl       ) llfound = .true.  
      IF (llfound) CYCLE
    ENDDO
    IF (llfound) CYCLE
    jg = jg + 1
    IF (jg>mxngroup) &
      & CALL ABOR1('SUVARBC: Insufficient allocation - increase mxngroup')
    WRITE(nulout,'(a,i4)') 'SUVARBC: Adding group ', jg
    yvarbc(jg)%bufrid = bufrid
    yvarbc(jg)%sensor = sensor
    yvarbc(jg)%channl = channl 
    yvarbc(jg)%ncount = 0 
    nparam = COUNT(lbc_pred_rad1c(sensor,channl,:))
    yvarbc(jg)%nparam = nparam
    ALLOCATE(yvarbc(jg)%predcs(nparam))
    ALLOCATE(yvarbc(jg)%params(nparam))
    ALLOCATE(yvarbc(jg)%param0(nparam))
    ALLOCATE(yvarbc(jg)%param5(nparam))
    ip = 0
    DO predcs = 0, mxnpred
      IF (.NOT. lbc_pred_rad1c(sensor,channl,predcs)) CYCLE
      ip = ip + 1
      yvarbc(jg)%predcs(ip) = predcs
      yvarbc(jg)%params(ip) = rmdi
      yvarbc(jg)%param0(ip) = rmdi
    ENDDO
    nobgroup = nobgroup + 1
    nobparam = nobparam + nparam
  ENDDO
ENDDO

DEALLOCATE(isbcomb)

WRITE(nulout,'(a,i5)') 'SUVARBC: Number of bias groups = ', nobgroup
WRITE(nulout,'(a,i5)') 'SUVARBC: Number of parameters  = ', nobparam

IF (lhook) CALL dr_hook('SUVARBC_GROUPS',1,zhook_handle)

END SUBROUTINE suvarbc_groups
!-----------------------------------------------------------------------------

SUBROUTINE suvarbc_update

INTEGER(KIND=JPIM) :: jg
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('SUVARBC_UPDATE',0,zhook_handle)

! Background = estimate from previous cycle
! -----------------------------------------
IF (nuptra==0) THEN
  DO jg = 1, nobgroup
    yvarbc(jg)%param0 = yvarbc(jg)%params
  ENDDO
ENDIF

! Trajectory = latest estimate
! ----------------------------
DO jg = 1, nobgroup
  yvarbc(jg)%param5 = yvarbc(jg)%params
ENDDO

IF (lhook) CALL dr_hook('SUVARBC_UPDATE',1,zhook_handle)

END SUBROUTINE suvarbc_update
!-----------------------------------------------------------------------------

SUBROUTINE suvarbc_predstat

REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('SUVARBC_PREDSTAT',0,zhook_handle)

! Predictor statistics are accumulated in RADTRB during the Jo
! calculation. They are finalized in STATPRED and then saved
! for use in the mimimization.

predxcnt(0:mxnpred,0:mxnpred) = 0
predmean(0:mxnpred)           = 0.0_JPRB
predxcov(0:mxnpred,0:mxnpred) = 0.0_JPRB

IF (lhook) CALL dr_hook('SUVARBC_PREDSTAT',1,zhook_handle)

END SUBROUTINE suvarbc_predstat
!-----------------------------------------------------------------------------

SUBROUTINE suvarbc_min   

! During minimization, parameter increments are defined with 
! respect to the estimates used in the latest trajectory run.
! The minimization therefore always starts with zero increments 
! for the parameters (see SUVAZX). In order to correctly 
! compute the background term (if any), the change-of-variable 
! routines for the parameter section of the control variable 
! therefore require the background parameters as well as the 
! estimates used in the latest trajectory run.

! Proper conditioning of the minimization depends on knowledge
! of the active data count for each bias group, and the (typical)
! observation error standard deviation for those data.

INTEGER(KIND=JPIM) :: ibufrid, isensor, ichannl, incount, inparam
INTEGER(KIND=JPIM) :: i, j, jg, jp, ip, jobs, jlev
INTEGER(KIND=JPIM) :: iret, info, ilen, ich, inobs
REAL(KIND=JPRB)    :: zinfo, zobserr, zbkgerr
REAL(KIND=JPRB)    :: zhook_handle

INTEGER(KIND=JPIM) :: indata(mxngroup)
REAL(KIND=JPRB)    :: zsfoesq(mxngroup)

REAL(KIND=JPRB)    :: zhessian(mxnparam,mxnparam)
REAL(KIND=JPRB)    :: zeignvec(mxnparam,mxnparam)
REAL(KIND=JPRB)    :: zeignval(mxnparam)
REAL(KIND=JPRB)    :: zsubdiag(mxnparam-1), ztau(mxnparam-1) 
REAL(KIND=JPRB)    :: zwork(mxnparam*mxnparam)

IF (lhook) CALL dr_hook('SUVARBC_MIN',0,zhook_handle)

WRITE(nulout,'(/,a)') 'SUVARBC: Setting up for minimization'

! Define nbg_rad1c (background constraints)
! -----------------------------------------------

!    default settings:

lbgconstr = .true.   ! include background constraints
nbg_HIRS     = 10000 ! equivalent number of observations
nbg_MSU      = 10000
nbg_SSU      = 10000
nbg_AMSUA    = 10000
nbg_AMSUB    = 10000
nbg_SSMI     = 10000
nbg_METEOSAT = 10000
nbg_GOESIMG  = 10000
nbg_AIRS     = 10000

!    override sensors:

WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for LBGCONSTR, NBG_[sensor]'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! nbg_rad1c<0 means no background constraint

IF (.NOT. lbgconstr) nbg_rad1c(:,:,:) = -1
nbg_rad1c(msensor_HIRS,    :,:) = nbg_HIRS
nbg_rad1c(msensor_MSU,     :,:) = nbg_MSU 
nbg_rad1c(msensor_SSU,     :,:) = nbg_SSU 
nbg_rad1c(msensor_AMSUA,   :,:) = nbg_AMSUA 
nbg_rad1c(msensor_AMSUB,   :,:) = nbg_AMSUB 
nbg_rad1c(msensor_SSMI,    :,:) = nbg_SSMI 
nbg_rad1c(msensor_METEOSAT,:,:) = nbg_METEOSAT 
nbg_rad1c(msensor_GOESIMG, :,:) = nbg_GOESIMG 
nbg_rad1c(msensor_AIRS,    :,:) = nbg_AIRS 

!    override individual channels:

WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for NBG_RAD1C'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)


! Get active data counts and typical obs error std dev
! ----------------------------------------------------
CALL GETDB('SUVARBC',0,iret,info,0,zinfo,0, &
          & -1, -1, -1, -1, -1, -1)  

ilen    = iret
indata  = 0
zsfoesq = 0.0_JPRB
DO jg = 1, nobgroup
  ibufrid = yvarbc(jg)%bufrid
  isensor = yvarbc(jg)%sensor
  ichannl = yvarbc(jg)%channl 
  DO jobs = 1, ilen
    IF (MOBHDR(jobs,MDB_SATID_AT_SAT)==ibufrid .AND. &
      & MOBHDR(jobs,MDBSSIA         )==isensor) THEN  
      DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1
        ich = NINT(ROBODY(jlev,MDBPPP))
        IF (ich==ichannl) THEN
          indata(jg)  = indata(jg)  + 1
          zsfoesq(jg) = zsfoesq(jg) + ROBODY(jlev,MDBFOE)**2
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

CALL PUTDB('SUVARBC',0,iret,info,0,zinfo,0)

! Sum over all PE's

CALL mpl_allreduce(indata ,'sum',ldreprod=.false.,CDSTRING='SUVARBC_MIN:')
CALL mpl_allreduce(zsfoesq,'sum',ldreprod=.false.,CDSTRING='SUVARBC_MIN:')
DO jg = 1, nobgroup
  incount = indata(jg)
  zobserr = 0.0_JPRB
  IF (incount>0) THEN
    zobserr = SQRT(zsfoesq(jg)/incount)
    IF (zobserr==0) CALL ABOR1('SUVARBC: Active data with zero obs error')
  ENDIF
  yvarbc(jg)%ncount = incount
  yvarbc(jg)%obserr = zobserr
ENDDO

! For each parameter group, set the background error std dev and
! precompute the transformation needed for change-of-variable routines
! --------------------------------------------------------------------
DO jg = 1, nobgroup

  incount = yvarbc(jg)%ncount
  inparam = yvarbc(jg)%nparam
  ALLOCATE(yvarbc(jg)%chgvar(inparam,inparam))
  ALLOCATE(yvarbc(jg)%cvarin(inparam,inparam))

  IF (incount==0) THEN ! this parameter group is not active in minimization;
                       ! use the identity for change-of-variable routines
    yvarbc(jg)%chgvar = 0.0_JPRB
    yvarbc(jg)%cvarin = 0.0_JPRB
    DO ip = 1, inparam
      yvarbc(jg)%chgvar(ip,ip) = 1.0_JPRB
      yvarbc(jg)%cvarin(ip,ip) = 1.0_JPRB
    ENDDO
    CYCLE
  ENDIF

! Set the background error, based on equivalent number of observations

  ALLOCATE(yvarbc(jg)%bkgerr(inparam))
  isensor = yvarbc(jg)%sensor
  ichannl = yvarbc(jg)%channl 
  zobserr = yvarbc(jg)%obserr
  DO ip = 1, inparam
    i = yvarbc(jg)%predcs(ip)
    inobs = nbg_rad1c(isensor,ichannl,i)
    IF (inobs>0) THEN
      yvarbc(jg)%bkgerr(ip) = zobserr/SQRT(REAL(inobs))
    ELSE
      yvarbc(jg)%bkgerr(ip) = -1.0_JPRB
    ENDIF
  ENDDO
  
! Approximate the Hessian for this parameter group, based on predictor 
! statistics collected in the previous trajectory run

  DO ip = 1, inparam
    i = yvarbc(jg)%predcs(ip)
    DO jp = ip, inparam
      j = yvarbc(jg)%predcs(jp)
      zhessian(ip,jp) = (incount/zobserr**2)*(predxcov(i,j) + &
                                            & predmean(i)*predmean(j))
      zhessian(jp,ip) = zhessian(ip,jp) ! (not necessary)
    ENDDO
    zbkgerr = yvarbc(jg)%bkgerr(ip)
    IF (zbkgerr>0) zhessian(ip,ip) = 1.0_JPRB/zbkgerr**2 + zhessian(ip,ip)
  ENDDO

! Compute the symmetric square root (using LAPACK routines DSYTRD and DSTEQR)

  IF (inparam==1) THEN
    zeignval(1) = zhessian(1,1)
    IF (zeignval(1)<=0) THEN
      WRITE(nulerr,*) 'SUVARBC: group ', jg, ' eigenvalue: ', zeignval(1)
      CALL ABOR1('SUVARBC: non-positive hessian')
    ENDIF
    yvarbc(jg)%chgvar(1,1) =          SQRT(zeignval(1))
    yvarbc(jg)%cvarin(1,1) = 1.0_JPRB/SQRT(zeignval(1))
  ELSE
    CALL dsytrd('U',inparam,zhessian,mxnparam,zeignval,zsubdiag,&
               &    ztau,zwork,mxnparam*mxnparam,info)
    IF (info/=0) THEN
      WRITE(nulerr,*) 'SUVARBC: info = ', info, ' on return from DSYTRD'
      CALL ABOR1('SUVARBC: problem with DSYTRD')
    ENDIF
    CALL dsteqr('I',inparam,zeignval,zsubdiag,zeignvec,mxnparam,zwork,info)
    IF (info/=0) THEN
      WRITE(nulerr,*) 'SUVARBC: info = ', info, ' on return from DSTEQR'
      CALL ABOR1('SUVARBC: problem with DSTEQR')
    ENDIF
    IF (ANY(zeignval(1:inparam)<=0)) THEN
      WRITE(nulerr,*) 'SUVARBC: group ', jg, ' eigenvalues: ', &
                                & zeignval(1:inparam)
      CALL ABOR1('SUVARBC: non-positive hessian')
    ENDIF
    DO ip = 1, inparam
      DO jp = ip, inparam
        yvarbc(jg)%chgvar(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
         & SQRT(         zeignval(1:inparam))*zeignvec(jp,1:inparam))  
        yvarbc(jg)%chgvar(jp,ip) = yvarbc(jg)%chgvar(ip,jp)
        yvarbc(jg)%cvarin(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
         & SQRT(1.0_JPRB/zeignval(1:inparam))*zeignvec(jp,1:inparam))  
        yvarbc(jg)%cvarin(jp,ip) = yvarbc(jg)%cvarin(ip,jp)
      ENDDO
    ENDDO
  ENDIF

ENDDO

IF (lhook) CALL dr_hook('SUVARBC_MIN',1,zhook_handle)

END SUBROUTINE suvarbc_min   
!-----------------------------------------------------------------------------

END SUBROUTINE suvarbc
!-----------------------------------------------------------------------------
