SUBROUTINE suvarbc
!-----------------------------------------------------------------------
!   SUVARBC - Set up variational bias correction of observations

!   Purpose. 
!   --------
!   Definition of bias groups and bias models; cycling of bias parameters
!   and group definitions; setup of change-of-variable routines for the
!   bias parameter section of the control vector.

!   Interface.
!   ----------
!   CALL SUVARBC ()

!   Implicit input:  
!      YVARBC
!      other contents of MODULE yomvarbc
!      NAMELIST namvarbc

!   Implicit output: 
!      YVARBC

!   Externals.
!   ----------
!   DSYTRD, DSTEQR from LAPACK

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        M Szyndel:  23-03-05 Add MSG, MTSAT and FY-2
!        T.Auligne:  09-12-05 Included scan bias correction (3 predictors)
!        T.Auligne:  09-12-05 Added Radiosonde mask option
!        D. Dee   :  19-12-05 Allow choice of predictors to change on the fly
!        N Bormann:  20-02-06 Add SSMIS, AMSRE, TMI
!        A Collard:  06-11-06 Add IASI                
!        N Bormann:  14-11-07 Flat VarBC for AMSU-A channel 3
!        V Guidard:  10-03-08 Modify call to rdvarbc
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB, JPIB
USE yomhook , ONLY : lhook, dr_hook
USE yomct0  , ONLY : nconf
USE yomancs , ONLY : rmdi 
USE yomlun  , ONLY : nulout, nulerr, nulnam
USE yomvar  , ONLY : nuptra, LREPRO4DVAR
USE yomtvrad, ONLY : mxsensor, &
                   & msensor_HIRS, msensor_MSU, msensor_SSU, &
                   & msensor_AMSUA, msensor_AMSUB, msensor_MHS, msensor_SSMI, &
                   & msensor_METEOSAT, msensor_GOESIMG, msensor_AIRS, &
                   & msensor_MTSATIMG, msensor_MSG, msensor_MSG_HR ,msensor_VISSR, &
                   & msensor_SSMIS, msensor_AMSRE, msensor_TMI, &
                   & msensor_IASI, airschan, iasichan, M__NumIASIChans
USE yomvarbc, ONLY : YVARBC, NOBGROUP, NOBPARAM, &
                   & JPMXNGROUP, JPMXNPRED, JPMXNPARAM, &
                   & MPREDXCNT, APREDMEAN, APREDXCOV, MPREDXHST, &
                   & LBC_RAD1C, LBC_PRED_RAD1C, &
                   & LBC_HIRS, LBC_MSU, LBC_SSU, &
                   & LBC_AMSUA, LBC_AMSUB, LBC_MHS, LBC_SSMI, &
                   & LBC_METEOSAT, LBC_GOESIMG, LBC_AIRS, LBC_IASI, &
                   & LBC_MSG     , LBC_MSG_HR, LBC_MTSATIMG, LBC_FY2, &
                   & LBC_SSMIS, LBC_AMSRE, LBC_TMI, LBC_IASI, &
                   & LCOLDSTART, LCS_STRICT, LCS, NCS_CONFIG, &
                   & LBGCONSTR, NBG_RAD1C, &
                   & NBG_HIRS, NBG_MSU, NBG_SSU, NBG_MSG_HR,&
                   & NBG_AMSUA, NBG_AMSUB, NBG_MHS, NBG_SSMI, &
                   & NBG_METEOSAT, NBG_GOESIMG, NBG_FY2, &
                   & NBG_MTSATIMG, NBG_MSG, NBG_AIRS, NBG_IASI, &
                   & NBG_SSMIS, NBG_AMSRE, NBG_TMI, &
                   & LCLDCOVER_AIRS, NCLDCOVER_AIRS, &
                   & LCONSTANT_VARBC, NBINS, &
                   & LMASKRS, IMASKRS, LMODE, &
                   & LCONSTANT_VARBC_ALL, LMASKRS_ALL, &
                   & LCLDCOVER_AIRS_ALL, LMODE_ALL

USE yomdb
USE MPL_MODULE, ONLY : MPL_ALLREDUCE

IMPLICIT NONE

LOGICAL         :: lltraj, llmin
REAL(KIND=JPRB) :: zhook_handle

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "prvarbc.intfb.h"
#include "rdvarbc.intfb.h"
#include "read_iasichans.intfb.h"

#include "namvarbc.h"
#include "openmp_obs.h"

IF (lhook) CALL dr_hook('SUVARBC',0,zhook_handle)

WRITE(nulout,'(/,a)') 'SUVARBC: Setting up variational bias correction'

lltraj = (iabs(nconf/100)==0)
llmin  = (iabs(nconf/100)==1)

! Allocate table for administration of bias groups
! ------------------------------------------------
ALLOCATE(YVARBC(JPMXNGROUP))

! Load table with cycled group definitions and parameter info
! -----------------------------------------------------------
CALL rdvarbc('VARBC.cycle',YVARBC,NOBGROUP,NOBPARAM,JPMXNGROUP,MPREDXHST)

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

INTEGER(KIND=JPIM) :: ibufrid, isensor, ichannl, ipredcs, inparam, jnparam
INTEGER(KIND=JPIM) :: icodetype
INTEGER(KIND=JPIM) :: j, jg, jp, ig, ip, ing, iret, info(1), ic, inc, ierr
REAL(KIND=JPRB)    :: zinfo(0), zparams(JPMXNPRED)
LOGICAL            :: llkeep, llfound
INTEGER(KIND=JPIM) :: jgkeep(JPMXNGROUP), inpredcs(JPMXNPRED)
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
lbc_MHS      = .true.
lbc_SSMI     = .true.
lbc_METEOSAT = .true.
lbc_GOESIMG  = .true.
lbc_MSG      = .true.
lbc_MSG_HR   = .true.
lbc_MTSATIMG = .true.
lbc_FY2      = .true.
lbc_AIRS     = .true.
lbc_IASI     = .true.
lbc_SSMIS    = .true.
lbc_AMSRE    = .true.
lbc_TMI      = .true.


! Get the IASI channels if required
CALL READ_IASICHANS(IERR)
IF (IERR == 1) CALL ABOR1('SUVARBC: Problem reading IASICHANS')

! default predictor switches:
! --------------------------
lbc_pred_rad1c(:,:,:) = .false.
lbc_pred_rad1c(msensor_HIRS    , 1:15, (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_MSU     , 1:4 , (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_SSU     , 1:3 , (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_AMSUA   , 3:14, (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_AMSUB   , 2:5 , (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_MHS     , 2:5 , (/0,1,2,    5,6,  8,9,10/)) = .true.
lbc_pred_rad1c(msensor_SSMI    , 1:7 , (/0,    3,4,    7,8,9,10/)) = .true.
lbc_pred_rad1c(msensor_METEOSAT, 1   , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_METEOSAT, 2   , (/0                     /)) = .true.
lbc_pred_rad1c(msensor_MSG     , 2:3 , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_MSG     , 4   , (/0                     /)) = .true.
lbc_pred_rad1c(msensor_MSG     , 6:7 , (/0                     /)) = .true.
lbc_pred_rad1c(msensor_MSG_HR  , 2:4 , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_MSG_HR  , 6:7 , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_GOESIMG , 2   , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_GOESIMG , 3   , (/0                     /)) = .true.
lbc_pred_rad1c(msensor_MTSATIMG, 3   , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_MTSATIMG, 1   , (/0                     /)) = .true.
lbc_pred_rad1c(msensor_VISSR   , 3   , (/0,1,2,  4             /)) = .true.
lbc_pred_rad1c(msensor_AIRS    , (/airschan/), (/0,1,2,5,6,8,9,10/)) = .true.
IF (M__NumIASIChans > 0) &
&  lbc_pred_rad1c(msensor_IASI , (/iasichan/), (/0,1,2,5,6,8,9,10/)) = .true.
lbc_pred_rad1c(msensor_SSMIS   , 1:11, (/0,1,2,  5,6,8,9,10,11/)) = .true.
lbc_pred_rad1c(msensor_SSMIS   , 12:18,(/0,    3,4,7,8,9,10,11/)) = .true.
lbc_pred_rad1c(msensor_SSMIS   , 19:24,(/0,1,2,  5,6,8,9,10,11/)) = .true.
lbc_pred_rad1c(msensor_AMSRE   , 1:12 ,(/0,    3,4,7,8,9,10,11/)) = .true.
lbc_pred_rad1c(msensor_TMI     , 1:9 , (/0,    3,4,7,8,9,10,11/)) = .true.

! set window channels back to flat corrections
! --------------------------------------------
lbc_pred_rad1c(msensor_HIRS    , 8, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_AMSUA   , 3:4, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_AMSUB   , 2, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_AIRS    , 325:914,  (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_IASI    , 380:1180, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_IASI    , 1820:2200,(/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_MHS     , 2, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_AIRS    , 325:914,  (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_IASI    , 380:1180, (/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_IASI    , 1820:2200,(/1,2,  5,6/)) = .false.
lbc_pred_rad1c(msensor_SSMIS   , 2, (/1,2,  5,6/)) = .false.

! default cold-start configuration:
! --------------------------------
lcoldstart = .false.  ! T = force a cold-start on all parameters
lcs(:)   = .false.  ! T = cold-start flag (either forced or automatic)
lcs_strict = .false.  ! T = do not allow choice of predictors to change on the fly
ncs_config = 1        ! use off-line predictor coefficients when available 

! switch on/off by sensor:
! -----------------------
WRITE(nulout,'(2a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for ', &
 & 'LCOLDSTART, LCS_STRICT, NCS_CONFIG, LBC_[sensor]'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

lbc_rad1c(:,:) = .false.
DO j = 1, SIZE(LBC_RAD1C,2)
  LBC_RAD1C(msensor_HIRS,    j) = LBC_HIRS     .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_HIRS,    j,:))  
  LBC_RAD1C(msensor_MSU,     j) = LBC_MSU      .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_MSU,     j,:))  
  LBC_RAD1C(msensor_SSU,     j) = LBC_SSU      .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_SSU,     j,:))  
  LBC_RAD1C(msensor_AMSUA,   j) = LBC_AMSUA    .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_AMSUA,   j,:))  
  LBC_RAD1C(msensor_AMSUB,   j) = LBC_AMSUB    .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_AMSUB,   j,:))  
  LBC_RAD1C(msensor_MHS,     j) = LBC_MHS      .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_MHS,   j,:))
  LBC_RAD1C(msensor_SSMI,    j) = LBC_SSMI     .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_SSMI,    j,:))  
  LBC_RAD1C(msensor_METEOSAT,j) = LBC_METEOSAT .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_METEOSAT,j,:))  
  LBC_RAD1C(msensor_MSG, j) = LBC_MSG  .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_MSG, j,:))  
  LBC_RAD1C(msensor_MSG_HR, j) = LBC_MSG_HR  .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_MSG_HR, j,:))
  LBC_RAD1C(msensor_GOESIMG, j) = LBC_GOESIMG  .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_GOESIMG, j,:))  
  LBC_RAD1C(msensor_MTSATIMG, j) = LBC_MTSATIMG  .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_MTSATIMG, j,:))  
  LBC_RAD1C(msensor_VISSR, j) = LBC_FY2  .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_VISSR, j,:))  
  LBC_RAD1C(msensor_AIRS,    j) = LBC_AIRS     .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_AIRS,    j,:))  
  LBC_RAD1C(msensor_IASI,    j) = LBC_IASI     .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_IASI,    j,:))
  LBC_RAD1C(msensor_SSMIS,   j) = LBC_SSMIS    .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_SSMIS,   j,:))  
  LBC_RAD1C(msensor_AMSRE,   j) = LBC_AMSRE    .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_AMSRE,   j,:))  
  LBC_RAD1C(msensor_TMI,   j)   = LBC_TMI    .AND. &
   & ANY(LBC_PRED_RAD1C(msensor_TMI,   j,:))  
ENDDO

! switch on/off individual sensor/channel/predictor combinations:
! --------------------------------------------------------------
WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for LBC_RAD1C, LBC_PRED_RAD1C'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! Ignore the cycled table if LCOLDSTART (force a cold start)
! -------------------------------------------------------------
IF (LCOLDSTART) THEN
  NOBGROUP = 0
  NOBPARAM = 0
  WRITE(nulout,'(a)') &
   & 'SUVARBC: Ignoring any cycled bias information - forcing a cold start'
ENDIF

! Delete or update any groups from the cycled varbc table that
! are not consistent with the current bias group definitions
! ------------------------------------------------------------
IF (NOBGROUP>0) THEN

  WRITE(nulout,'(a)') 'SUVARBC: Checking cycled bias group table'
   
  ig = 0
  DO jg = 1, NOBGROUP
    isensor = YVARBC(jg)%NSENSOR
    ichannl = YVARBC(jg)%NCHANNL
    inparam = YVARBC(jg)%NPARAM

    IF (LCS_STRICT) THEN ! Strict check: All entries in cycled table must 
                         ! correspond to LBC_PRED_RAD1C(isensor,ichannl,:)

      llkeep = LBC_RAD1C(isensor,ichannl) .AND. &
             & inparam==COUNT(LBC_PRED_RAD1C(isensor,ichannl,:))
  
      IF (llkeep) THEN   ! all predictors must be identical
        DO ip = 1, inparam
          ipredcs = YVARBC(jg)%NPREDCS(ip)
          llkeep = llkeep .AND. LBC_PRED_RAD1C(isensor,ichannl,ipredcs)
        ENDDO
      ENDIF

    ELSE                 ! Not so strict: Initialise from table when possible

      llkeep = LBC_RAD1C(isensor,ichannl)

      IF (llkeep) THEN
        jnparam = inparam
        zparams(1:jnparam) = YVARBC(jg)%APARAMS ! save cycled parameter values
        inpredcs(1:jnparam) = YVARBC(jg)%NPREDCS ! save cycled predictor choices
        inparam = COUNT(LBC_PRED_RAD1C(isensor,ichannl,:))
        IF (inparam/=jnparam) THEN ! reallocate arrays if necessary
          WRITE(nulout,'(a,i4)') 'SUVARBC: Changing predictors for group ', jg
          DEALLOCATE(YVARBC(jg)%NPREDCS) 
          DEALLOCATE(YVARBC(jg)%APARAMS) 
          DEALLOCATE(YVARBC(jg)%APARAM0) 
          DEALLOCATE(YVARBC(jg)%APARAM5) 
          YVARBC(jg)%NPARAM = inparam
          ALLOCATE(YVARBC(jg)%NPREDCS(inparam))
          ALLOCATE(YVARBC(jg)%APARAMS(inparam))
          ALLOCATE(YVARBC(jg)%APARAM0(inparam))
          ALLOCATE(YVARBC(jg)%APARAM5(inparam))
          NOBPARAM = NOBPARAM + inparam - jnparam
        ENDIF
        ip = 0           ! reset predictor choices and parameter values
        DO ipredcs = 0, JPMXNPRED
          IF (.NOT. LBC_PRED_RAD1C(isensor,ichannl,ipredcs)) CYCLE
          ip = ip + 1
          YVARBC(jg)%NPREDCS(ip) = ipredcs
          YVARBC(jg)%APARAMS(ip) = 0.0_JPRB
          DO jp = 1, jnparam ! pick up cycled parameter value if it exists
            IF (inpredcs(jp)==ipredcs) YVARBC(jg)%APARAMS(ip) = zparams(jp)
          ENDDO
        ENDDO
        YVARBC(jg)%APARAM0 = YVARBC(jg)%APARAMS
      ENDIF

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

  IF (ing/=NOBGROUP) THEN
    NOBGROUP = 0
    NOBPARAM = 0
    DO ig = 1, ing
      jg = jgkeep(ig)
      inparam = YVARBC(jg)%NPARAM
      IF (ig/=jg) THEN
        YVARBC(ig)%NSENSOR = YVARBC(jg)%NSENSOR
        YVARBC(ig)%NBUFRID = YVARBC(jg)%NBUFRID
        YVARBC(ig)%NCHANNL = YVARBC(jg)%NCHANNL
        YVARBC(ig)%NCOUNT  = YVARBC(jg)%NCOUNT
        IF (inparam/=YVARBC(ig)%NPARAM) THEN
          DEALLOCATE(YVARBC(ig)%NPREDCS) 
          DEALLOCATE(YVARBC(ig)%APARAMS) 
          DEALLOCATE(YVARBC(ig)%APARAM0) 
          DEALLOCATE(YVARBC(ig)%APARAM5) 
          YVARBC(ig)%NPARAM = inparam
          ALLOCATE(YVARBC(ig)%NPREDCS(inparam))
          ALLOCATE(YVARBC(ig)%APARAMS(inparam))
          ALLOCATE(YVARBC(ig)%APARAM0(inparam))
          ALLOCATE(YVARBC(ig)%APARAM5(inparam))
        ENDIF
        YVARBC(ig)%NPREDCS = YVARBC(jg)%NPREDCS
        YVARBC(ig)%APARAMS = YVARBC(jg)%APARAMS
        YVARBC(ig)%APARAM0 = YVARBC(jg)%APARAMS
      ENDIF
      NOBGROUP = NOBGROUP + 1
      NOBPARAM = NOBPARAM + inparam
    ENDDO
  ENDIF

  WRITE(nulout,'(a,i4,a,i5,a)') &
   & 'SUVARBC: Retaining ', NOBGROUP, ' groups with ', &
   &                          NOBPARAM, ' parameters'  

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

! ROBSU(:,MDB_SATID_AT_SAT) contains bufrid
! ROBSU(:,MDBSSIA) contains sensor

ALLOCATE(isbcomb(NROWS_ROBSU,3))

ic = 0
DO isensor = 0, MXSENSOR ! For each sensor, ..
  ibufrid = -1
  icodetype = -1
  DO j = 1, NROWS_ROBSU ! .. find all bufrid's
    IF (ROBSU(j,MDBSSIA         )/=isensor) CYCLE
    IF (ROBSU(j,MDB_SATID_AT_SAT)==ibufrid &
       & .AND. ROBSU(j,MDB_CODETYPE_AT_HDR)==icodetype) CYCLE ! duplicate
    ibufrid = ROBSU(j,MDB_SATID_AT_SAT)
    icodetype = ROBSU(j,MDB_CODETYPE_AT_HDR)
    ic = ic + 1
    isbcomb(ic,1) = isensor
    isbcomb(ic,2) = ibufrid
    isbcomb(ic,3) = ROBSU(j,MDB_CODETYPE_AT_HDR)
  ENDDO 
ENDDO
inc = ic

CALL putdb('GETSATID', 0, iret, info, 0, zinfo, 0)

jg = NOBGROUP
DO ic = 1, inc ! loop over sensor/bufrid combinations
  isensor = isbcomb(ic,1)
  ibufrid = isbcomb(ic,2)
  icodetype = isbcomb(ic,3)
  IF (.NOT. ANY(LBC_RAD1C(isensor,:))) CYCLE
  DO ichannl = 1, SIZE(LBC_RAD1C,2)
    IF (.NOT. LBC_RAD1C(isensor,ichannl)) CYCLE

    llfound = .false.
    DO ig = 1, NOBGROUP
      IF (YVARBC(ig)%NBUFRID==ibufrid .AND. &
        & YVARBC(ig)%NSENSOR==isensor .AND. &
        & YVARBC(ig)%NCODETYPE==icodetype .AND. &
        & YVARBC(ig)%NCHANNL==ichannl       ) llfound = .true.  
      IF (llfound) CYCLE
    ENDDO
    IF (llfound) CYCLE
    jg = jg + 1
    IF (jg>JPMXNGROUP) &
      & CALL ABOR1('SUVARBC: Insufficient allocation - increase JPMXNGROUP')
    WRITE(nulout,'(a,i4)') 'SUVARBC: Adding group ', jg
    YVARBC(jg)%NBUFRID = ibufrid
    YVARBC(jg)%NSENSOR = isensor
    YVARBC(jg)%NCHANNL = ichannl 
    YVARBC(jg)%NCODETYPE = icodetype 
    YVARBC(jg)%NCOUNT = 0 
    inparam = COUNT(LBC_PRED_RAD1C(isensor,ichannl,:))
    YVARBC(jg)%NPARAM = inparam
    ALLOCATE(YVARBC(jg)%NPREDCS(inparam))
    ALLOCATE(YVARBC(jg)%APARAMS(inparam))
    ALLOCATE(YVARBC(jg)%APARAM0(inparam))
    ALLOCATE(YVARBC(jg)%APARAM5(inparam))
    ip = 0
    DO ipredcs = 0, JPMXNPRED
      IF (.NOT. LBC_PRED_RAD1C(isensor,ichannl,ipredcs)) CYCLE
      ip = ip + 1
      YVARBC(jg)%NPREDCS(ip) = ipredcs
      YVARBC(jg)%APARAMS(ip) = 0.0_JPRB
      YVARBC(jg)%APARAM0(ip) = 0.0_JPRB
    ENDDO
    LCS(jg) = .true.
    NOBGROUP = NOBGROUP + 1
    NOBPARAM = NOBPARAM + inparam
  ENDDO
ENDDO

DEALLOCATE(isbcomb)

WRITE(nulout,'(a,i5)') 'SUVARBC: Number of bias groups = ', NOBGROUP
WRITE(nulout,'(a,i5)') 'SUVARBC: Number of parameters  = ', NOBPARAM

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
  DO jg = 1, NOBGROUP
    YVARBC(jg)%APARAM0 = YVARBC(jg)%APARAMS
  ENDDO
ENDIF

! Trajectory = latest estimate
! ----------------------------
DO jg = 1, NOBGROUP
  YVARBC(jg)%APARAM5 = YVARBC(jg)%APARAMS
ENDDO

IF (lhook) CALL dr_hook('SUVARBC_UPDATE',1,zhook_handle)

END SUBROUTINE suvarbc_update
!-----------------------------------------------------------------------------

SUBROUTINE suvarbc_predstat

REAL(KIND=JPRB)    :: zhook_handle
INTEGER(KIND=JPIM) :: jg

IF (lhook) CALL dr_hook('SUVARBC_PREDSTAT',0,zhook_handle)

! Predictor statistics are accumulated in RADTRB during the Jo
! calculation. They are finalized in STATPRED and then saved
! for use in the mimimization.

mpredxcnt(0:JPMXNPRED,0:JPMXNPRED) = 0
apredmean(0:JPMXNPRED)           = 0.0_JPRB
apredxcov(0:JPMXNPRED,0:JPMXNPRED) = 0.0_JPRB

DO jg = 1, NOBGROUP
  IF ((NCS_CONFIG/=2).OR.(ALL(YVARBC(jg)%APARAMS/=RMDI))) mpredxhst(jg,1:NBINS) = 0
ENDDO  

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

INTEGER(KIND=JPIM) :: ibufrid, isensor, ichannl, incount, inparam, icodetype
INTEGER(KIND=JPIM) :: i, j, jg, jp, ip, jobs, jlev
INTEGER(KIND=JPIM) :: iret, info(1), ilen, ich, inobs
REAL(KIND=JPRB)    :: zinfo(0), zobserr, zbkgerr
REAL(KIND=JPRB)    :: zhook_handle

INTEGER(KIND=JPIM) :: indata(JPMXNGROUP)
REAL(KIND=JPRB)    :: zsfoesq(JPMXNGROUP)
INTEGER(KIND=JPIB) :: isfoesq(JPMXNGROUP)

REAL(KIND=JPRB)    :: zhessian(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: zeignvec(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: zeignval(JPMXNPARAM)
REAL(KIND=JPRB)    :: zsubdiag(JPMXNPARAM-1), ztau(JPMXNPARAM-1) 
REAL(KIND=JPRB)    :: zwork(JPMXNPARAM*JPMXNPARAM)
REAL(KIND=JPRB)    :: ZMAX

IF (lhook) CALL dr_hook('SUVARBC_MIN',0,zhook_handle)

WRITE(nulout,'(/,a)') 'SUVARBC: Setting up for minimization'

! Default AIRS VISNIR cloud cover masking for updating VARBC:
! -----------------------------------------------------------
LCLDCOVER_AIRS      = .FALSE.
LCLDCOVER_AIRS_ALL  = .FALSE.
NCLDCOVER_AIRS      = 100

! Default constant VARBC in minimisation:
! ---------------------------------------
LCONSTANT_VARBC     = .FALSE.
LCONSTANT_VARBC_ALL = .FALSE.

! Default Radio-sonde mask:
! -------------------------
LMASKRS             = .FALSE.
LMASKRS_ALL         = .FALSE.
IMASKRS(:,:)        = 0

! Default metric:(false='MEAN', true='MODE')
! -------------------------
LMODE               = .FALSE. 
LMODE_ALL           = .FALSE. 

! Define NBG_RAD1C (background constraints)
! -----------------------------------------------

!    default settings:

lbgconstr = .true.   ! include background constraints
nbg_HIRS     = 10000 ! equivalent number of observations
nbg_MSU      = 10000
nbg_SSU      = 10000
nbg_AMSUA    = 10000
nbg_AMSUB    = 10000
nbg_MHS      = 10000
nbg_SSMI     = 10000
nbg_METEOSAT = 10000
nbg_MSG      = 10000
nbg_MSG_HR   = 10000
nbg_GOESIMG  = 10000
nbg_MTSATIMG = 10000
nbg_FY2      = 10000
nbg_AIRS     = 10000
nbg_IASI     = 10000
nbg_SSMIS    = 10000
nbg_AMSRE    = 10000
nbg_TMI      = 10000

!    override sensors:

WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for LBGCONSTR, NBG_[sensor] and switches'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! NBG_RAD1C<0 means no background constraint

IF (LBGCONSTR) THEN
  NBG_RAD1C(msensor_HIRS,    :,:) = NBG_HIRS
  NBG_RAD1C(msensor_MSU,     :,:) = NBG_MSU 
  NBG_RAD1C(msensor_SSU,     :,:) = NBG_SSU 
  NBG_RAD1C(msensor_AMSUA,   :,:) = NBG_AMSUA 
  NBG_RAD1C(msensor_AMSUB,   :,:) = NBG_AMSUB 
  NBG_RAD1C(msensor_MHS,     :,:) = NBG_MHS
  NBG_RAD1C(msensor_SSMI,    :,:) = NBG_SSMI 
  NBG_RAD1C(msensor_METEOSAT,:,:) = NBG_METEOSAT 
  NBG_RAD1C(msensor_MSG     ,:,:) = NBG_MSG 
  NBG_RAD1C(msensor_MSG_HR  ,:,:) = NBG_MSG_HR
  NBG_RAD1C(msensor_GOESIMG, :,:) = NBG_GOESIMG 
  NBG_RAD1C(msensor_MTSATIMG,:,:) = NBG_MTSATIMG 
  NBG_RAD1C(msensor_VISSR   ,:,:) = NBG_FY2
  NBG_RAD1C(msensor_AIRS,    :,:) = NBG_AIRS
  NBG_RAD1C(msensor_IASI,    :,:) = NBG_IASI
  NBG_RAD1C(msensor_SSMIS,   :,:) = NBG_SSMIS 
  NBG_RAD1C(msensor_AMSRE,   :,:) = NBG_AMSRE 
  NBG_RAD1C(msensor_TMI,     :,:) = NBG_TMI 

ELSE
  NBG_RAD1C(:,:,:) = -1
ENDIF

LCLDCOVER_AIRS(:,:,:)  = LCLDCOVER_AIRS_ALL
LCONSTANT_VARBC(:,:,:) = LCONSTANT_VARBC_ALL
LMASKRS(:,:,:)         = LMASKRS_ALL
LMODE(:,:)             = LMODE_ALL

!    override individual channels:

WRITE(nulout,'(a)') &
 & 'SUVARBC: Reading namelist NAMVARBC for NBG_RAD1C'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! Load Radio-sonde mask
! ---------------------
IF (ANY(LMASKRS)) THEN
  WRITE(NULOUT,'(a)') 'SUVARBC: Opening radiosonde mask file'
  IMASKRS = 0
  OPEN(169,FILE='mask_asc')
  READ(169,'(1X,90I1)') IMASKRS
  CLOSE(169)
ENDIF  

! Get active data counts and typical obs error std dev
! ----------------------------------------------------
CALL GETDB('SUVARBC',0,iret,info,0,zinfo,0, &
          & -1, -1, -1, -1, -1, -1)  

ilen    = iret
indata  = 0
IF(.NOT.LREPRO4DVAR)THEN
  zsfoesq = 0.0_JPRB
  DO jg = 1, NOBGROUP
    ibufrid = YVARBC(jg)%NBUFRID
    isensor = YVARBC(jg)%NSENSOR
    ichannl = YVARBC(jg)%NCHANNL
    icodetype = YVARBC(jg)%NCODETYPE
    DO jobs = 1, ilen
    IF (ROBHDR(jobs,MDB_SATID_AT_SAT)    == ibufrid .AND. &
      & ROBHDR(jobs,MDBSSIA         )    == isensor .AND. &
      & ROBHDR(jobs,MDB_CODETYPE_AT_HDR) == icodetype) THEN  
  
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
ELSE
   
! For bit reproducible sum we do sum's in 64-bit integers - to guard
! against integer overflow we check in reals first. The reals have
! been scaled by 10**6 before summing.

  isfoesq = 0
  ZMAX=2*(1024_JPIB**6-1)
  DO jg = 1, NOBGROUP
    ibufrid = YVARBC(jg)%NBUFRID
    isensor = YVARBC(jg)%NSENSOR
    ichannl = YVARBC(jg)%NCHANNL
  icodetype = YVARBC(jg)%NCODETYPE

    DO jobs = 1, ilen
    IF (ROBHDR(jobs,MDB_SATID_AT_SAT)    == ibufrid .AND. &
      & ROBHDR(jobs,MDBSSIA         )    == isensor .AND. &
      & ROBHDR(jobs,MDB_CODETYPE_AT_HDR) == icodetype) THEN  
        DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1
          ich = NINT(ROBODY(jlev,MDBPPP))
          IF (ich==ichannl) THEN
            indata(jg)  = indata(jg)  + 1
            IF(REAL(isfoesq(jg)) + 1000000.0_JPRB*ROBODY(jlev,MDBFOE)**2 > & 
             &  ZMAX .OR. &
             & REAL(isfoesq(jg)) + 1000000.0_JPRB*ROBODY(jlev,MDBFOE)**2 < &
             & -ZMAX ) THEN
               CALL ABOR1('SUVABC:SUM MAY EXCEED 64bit INTEGER LIMIT')
            ENDIF
            isfoesq(jg) = isfoesq(jg) + INT(1000000.0_JPRB*ROBODY(jlev,MDBFOE)**2)
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDIF


CALL PUTDB('SUVARBC',0,iret,info,0,zinfo,0)

! Sum over all PE's

CALL mpl_allreduce(indata ,'sum',ldreprod=.true.,CDSTRING='SUVARBC:SUVARBC_MIN')
IF(.NOT.LREPRO4DVAR)THEN
  CALL mpl_allreduce(zsfoesq,'sum',ldreprod=.true.,CDSTRING='SUVARBC:SUVARBC_MIN')
  DO jg = 1, NOBGROUP
    incount = indata(jg)
    zobserr = 0.0_JPRB
    IF (incount>0) THEN
      zobserr = SQRT(zsfoesq(jg)/incount)
      IF (zobserr==0) CALL ABOR1('SUVARBC: Active data with zero obs error')
    ENDIF
    YVARBC(jg)%NCOUNT = incount
    YVARBC(jg)%OBSERR = zobserr
  ENDDO
ELSE
  CALL mpl_allreduce(isfoesq,'sum',ldreprod=.false.,CDSTRING='SUVARBC:SUVARBC_MIN')
  DO jg = 1, NOBGROUP
    incount = indata(jg)
    zobserr = 0.0_JPRB
    IF (incount>0) THEN
      zobserr = 0.000001_JPRB*isfoesq(jg)
      zobserr = SQRT(zobserr/incount)
      IF (zobserr==0) CALL ABOR1('SUVARBC: Active data with zero obs error')
    ENDIF
    YVARBC(jg)%NCOUNT = incount
    YVARBC(jg)%OBSERR = zobserr
  ENDDO
ENDIF

! For each parameter group, set the background error std dev and
! precompute the transformation needed for change-of-variable routines
! --------------------------------------------------------------------
DO jg = 1, NOBGROUP

  incount = YVARBC(jg)%NCOUNT
  inparam = YVARBC(jg)%NPARAM
  ALLOCATE(YVARBC(jg)%ACHGVAR(inparam,inparam))
  ALLOCATE(YVARBC(jg)%ACVARIN(inparam,inparam))

  IF (incount==0) THEN ! this parameter group is not active in minimization;
                       ! use the identity for change-of-variable routines
    YVARBC(jg)%ACHGVAR = 0.0_JPRB
    YVARBC(jg)%ACVARIN = 0.0_JPRB
    DO ip = 1, inparam
      YVARBC(jg)%ACHGVAR(ip,ip) = 1.0_JPRB
      YVARBC(jg)%ACVARIN(ip,ip) = 1.0_JPRB
    ENDDO
    CYCLE
  ENDIF

! Set the background error, based on equivalent number of observations

  ALLOCATE(YVARBC(jg)%BKGERR(inparam))
  isensor = YVARBC(jg)%NSENSOR
  ichannl = YVARBC(jg)%NCHANNL 
  zobserr = YVARBC(jg)%OBSERR
  DO ip = 1, inparam
    i = YVARBC(jg)%NPREDCS(ip)
    inobs = NBG_RAD1C(isensor,ichannl,i)
    IF (inobs>0) THEN
      YVARBC(jg)%BKGERR(ip) = zobserr/SQRT(REAL(inobs))
    ELSE
      YVARBC(jg)%BKGERR(ip) = -1.0_JPRB
    ENDIF
  ENDDO
  
! Approximate the Hessian for this parameter group, based on predictor 
! statistics collected in the previous trajectory run

  DO ip = 1, inparam
    i = YVARBC(jg)%NPREDCS(ip)
    DO jp = ip, inparam
      j = YVARBC(jg)%NPREDCS(jp)
      zhessian(ip,jp) = (incount/zobserr**2)*(APREDXCOV(i,j) + &
                                            & APREDMEAN(i)*APREDMEAN(j))
      zhessian(jp,ip) = zhessian(ip,jp) ! (not necessary)
    ENDDO
    zbkgerr = YVARBC(jg)%BKGERR(ip)
    IF (zbkgerr>0) zhessian(ip,ip) = 1.0_JPRB/zbkgerr**2 + zhessian(ip,ip)
  ENDDO

! Compute the symmetric square root (using LAPACK routines DSYTRD and DSTEQR)

  IF (inparam==1) THEN
    zeignval(1) = zhessian(1,1)
    IF (zeignval(1)<=0) THEN
      WRITE(nulerr,*) 'SUVARBC: group ', jg, ' eigenvalue: ', zeignval(1)
      CALL ABOR1('SUVARBC: non-positive hessian')
    ENDIF
    YVARBC(jg)%ACHGVAR(1,1) =          SQRT(zeignval(1))
    YVARBC(jg)%ACVARIN(1,1) = 1.0_JPRB/SQRT(zeignval(1))
  ELSE
    CALL dsytrd('U',inparam,zhessian,JPMXNPARAM,zeignval,zsubdiag,&
               &    ztau,zwork,JPMXNPARAM*JPMXNPARAM,info(1))
    IF (info(1)/=0) THEN
      WRITE(nulerr,*) 'SUVARBC: info = ', info(1), ' on return from DSYTRD'
      CALL ABOR1('SUVARBC: problem with DSYTRD')
    ENDIF
    CALL dsteqr('I',inparam,zeignval,zsubdiag,zeignvec,JPMXNPARAM,zwork,info(1))
    IF (info(1)/=0) THEN
      WRITE(nulerr,*) 'SUVARBC: info = ', info(1), ' on return from DSTEQR'
      CALL ABOR1('SUVARBC: problem with DSTEQR')
    ENDIF
    IF (ANY(zeignval(1:inparam)<=0)) THEN
      WRITE(nulerr,*) 'SUVARBC: group ', jg, ' eigenvalues: ', &
                                & zeignval(1:inparam)
      CALL ABOR1('SUVARBC: non-positive hessian')
    ENDIF
    DO ip = 1, inparam
      DO jp = ip, inparam
        YVARBC(jg)%ACHGVAR(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
         & SQRT(         zeignval(1:inparam))*zeignvec(jp,1:inparam))  
        YVARBC(jg)%ACHGVAR(jp,ip) = YVARBC(jg)%ACHGVAR(ip,jp)
        YVARBC(jg)%ACVARIN(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
         & SQRT(1.0_JPRB/zeignval(1:inparam))*zeignvec(jp,1:inparam))  
        YVARBC(jg)%ACVARIN(jp,ip) = YVARBC(jg)%ACVARIN(ip,jp)
      ENDDO
    ENDDO
  ENDIF

ENDDO

IF (lhook) CALL dr_hook('SUVARBC_MIN',1,zhook_handle)

END SUBROUTINE suvarbc_min   
!-----------------------------------------------------------------------------

END SUBROUTINE suvarbc
!-----------------------------------------------------------------------------
