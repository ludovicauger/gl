MODULE varbc_sfcobs
!-----------------------------------------------------------------------
!   VARBC_SFCOBS - Module for variational bias correction of surface observations

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction of surface observations

!   Author.
!   -------
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    This module for surface observations

!   Modifications.
!   --------------
!   Paul Poli     March 2014    Remove subtypes, separate PS and APD

!------------------------------------------------------------------------

USE parkind1  , ONLY : JPIM, JPRB
USE yomhook   , ONLY : LHOOK, DR_HOOK
USE yomlun    , ONLY : NULOUT, NULNAM
USE yomancs   , ONLY : RMDI, NMDI
USE YOMMKODB  , ONLY : NTBMAR, NTFMAR
USE varbc_pred, ONLY : NPREDCS_SFCOBS, NQCPARMS
USE varbc_table, ONLY: CSTART_ZERO
USE yomdb

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC lbc_sfcobs, lbc_sfcobs_ps, lbc_sfcobs_apd, lcoldstart_sfcobs
PUBLIC varbc_sfcobs_config, varbc_sfcobs_groups
PUBLIC varbc_sfcobs_varbcix, varbc_sfcobs_pred
PUBLIC varbc_sfcobs_min, varbc_sfcobs_groupdescr

INTERFACE varbc_sfcobs_config
  MODULE PROCEDURE config
END INTERFACE varbc_sfcobs_config

INTERFACE varbc_sfcobs_groups
  MODULE PROCEDURE find_groups
END INTERFACE varbc_sfcobs_groups

INTERFACE varbc_sfcobs_groupdescr
  MODULE PROCEDURE groupdescr
END INTERFACE varbc_sfcobs_groupdescr

INTERFACE varbc_sfcobs_pred
  MODULE PROCEDURE get_predictors
END INTERFACE varbc_sfcobs_pred

INTERFACE varbc_sfcobs_varbcix
  MODULE PROCEDURE set_varbcix
END INTERFACE varbc_sfcobs_varbcix

INTERFACE varbc_sfcobs_min
  MODULE PROCEDURE get_min
END INTERFACE varbc_sfcobs_min

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_SFCOBS'

! -------------------------------------------------


! Table for available statid/reportype/varno/ppcode/stalt
! -------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: len_statid = 8   ! length of station id string in ODB

INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = SIZE(NPREDCS_SFCOBS) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: jpmxnqc = NQCPARMS ! max number of quality control parameters

! Table for settings, by varno only
! ---------------------------------
TYPE type_config
  CHARACTER(LEN=20)  :: name              ! configuration name
  INTEGER(KIND=JPIM) :: nvarno            ! variable number
  INTEGER(KIND=JPIM) :: nparam            ! number of parameters
  INTEGER(KIND=JPIM) :: npredcs(jpmxnp)   ! list of predictors
  LOGICAL            :: llconst(jpmxnp)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: zparams(jpmxnp)   ! a priori parameter values
  REAL(KIND=JPRB)    :: dfgdep            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: qcparms(jpmxnqc)  ! quality control parameters
  INTEGER(KIND=JPIM) :: ncstart           ! cold start option
  INTEGER(KIND=JPIM) :: nbgstdv_ndays     ! minimum #days for bkg constraint
  INTEGER(KIND=JPIM) :: nbgstdv_min       ! minimum eqv #obs for bkg constraint
  LOGICAL            :: lreset            ! flag to reset parameters
  LOGICAL            :: llmode            ! flag for mode correction
END TYPE type_config

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(type_config)  :: yconfig(1:2)        ! PS and APD
LOGICAL            :: lbc_sfcobs, &
                    & lbc_sfcobs_ps,        lbc_sfcobs_apd, &
                    & lcoldstart_sfcobs, &
                    & lconst_ps,            lconst_apd, &
                    & lmode_ps,             lmode_apd
INTEGER(KIND=JPIM) :: nbg_sfcobs_min_ps,    nbg_sfcobs_min_apd, &
                    & nbg_sfcobs_ndays_ps,  nbg_sfcobs_ndays_apd

NAMELIST /NAMVARBC_SFCOBS/ yconfig, &
                    & lbc_sfcobs_ps,        lbc_sfcobs_apd, &
                    & lcoldstart_sfcobs, &
                    & lconst_ps,            lconst_apd, &
                    & lmode_ps,             lmode_apd, &
                    & nbg_sfcobs_min_ps,    nbg_sfcobs_min_apd, &
                    & nbg_sfcobs_ndays_ps,  nbg_sfcobs_ndays_apd
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE config

!-----------------------------------------------------------------------
!   config - Configure surface observations VarBC

!   Interface.
!   ----------
!   CALL config

!   Author.
!   -------
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    Implement surface observations

!   Modifications.
!   --------------
!   Dee    Original template               2008/03/01
!   Poli   Surface observations implementation 2010/07/30
!   Poli   Remove subtypes, separate PS and APD 2014/03/24
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ic
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (config)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') myname//': Configuring surface observations VarBC'

ic = 0

ic = ic + 1
yconfig(ic)%name          = 'PS'
yconfig(ic)%nvarno        = 110
yconfig(ic)%nparam        = 1
yconfig(ic)%npredcs(:)    = NPREDCS_SFCOBS   ! available predictors for surface observations
yconfig(ic)%zparams(:)    = RMDI         ! a priori parameter estimates
yconfig(ic)%dfgdep        = 3000._JPRB   ! histogram range +/- 15 hPa
yconfig(ic)%qcparms       = (/99999.0_JPRB,3000.0_JPRB/)  ! quality control parameters
yconfig(ic)%ncstart       = CSTART_ZERO  ! cold start option
yconfig(ic)%lreset        = .false.      ! force reset

ic = ic + 1
yconfig(ic)%name          = 'APD'
yconfig(ic)%nvarno        = 128
yconfig(ic)%nparam        = 1
yconfig(ic)%npredcs(:)    = NPREDCS_SFCOBS   ! available predictors for surface observations
yconfig(ic)%zparams(:)    = RMDI         ! a priori parameter estimates
yconfig(ic)%dfgdep        = 0.100_JPRB   ! histogram range +/- 0.5 m
yconfig(ic)%qcparms       = (/99999.0_JPRB,0.100_JPRB/)  ! quality control parameters
yconfig(ic)%ncstart       = CSTART_ZERO  ! cold start option
yconfig(ic)%lreset        = .false.      ! force reset

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
lcoldstart_sfcobs = .false. ! If this is true, then force cold-start for all SFCOBS varnos (PS and APD)

! Switches by variable number:
! ------------------
lbc_sfcobs_ps  = .false. ! If this is false then no variational bias correction for PS
lbc_sfcobs_apd = .false. ! If this is false then no variational bias correction for APD

! All parameters constant:
! -----------------------
lconst_ps  = .false.
lconst_apd = .false.

! Correct mode rather than mean:
! -----------------------------
lmode_ps  = .false.
lmode_apd = .false.

! Equivalent number of obs for doing half the work
! ------------------------------------------------
nbg_sfcobs_min_ps  = 6
nbg_sfcobs_min_apd = 6

! Or, minimum number of days
! --------------------------
nbg_sfcobs_ndays_ps  = 10
nbg_sfcobs_ndays_apd = 10

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, first iteration'
CALL posnam(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)
      
! mapping between PS/APD and the various configurations
!------------------------------------------------------
ic = 0
ic = ic + 1
IF (.NOT. (lbc_sfcobs_ps))  yconfig(ic)%nparam = 0    
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays_ps
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min_ps
yconfig(ic)%llconst(:)    = lconst_ps
yconfig(ic)%llmode        = lmode_ps
ic = ic + 1
IF (.NOT. (lbc_sfcobs_apd)) yconfig(ic)%nparam = 0
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays_apd
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min_apd
yconfig(ic)%llconst(:)    = lconst_apd
yconfig(ic)%llmode        = lmode_apd

! Override settings for individual predictors: (yconfig)
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, second iteration'
CALL posnam(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)

LBC_SFCOBS = LBC_SFCOBS_PS .OR. LBC_SFCOBS_APD

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE config
!-----------------------------------------------------------------------------

SUBROUTINE encode_groupkey (cdkey, &
  & cdstatid, kreptype, kvarno, zppcode, zstalt)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: cdkey
CHARACTER(LEN=*)  , INTENT(IN)  :: cdstatid
INTEGER(KIND=JPIM), INTENT(IN)  :: kreptype, kvarno
REAL(KIND=JPRB)   , INTENT(IN)  :: zppcode, zstalt

REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=8)  :: cppcode
CHARACTER(LEN=6)  :: cstalt

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

IF (zppcode/=NMDI.AND.kvarno==110) THEN
  write(cppcode,'(i8)') NINT(zppcode)
ELSE
  cppcode="    NULL"
ENDIF
IF (zstalt/=RMDI) THEN
  write(cstalt,'(i6)') NINT(zstalt)
ELSE
  cstalt="  NULL"
ENDIF
WRITE(cdkey,'(a8,i6,i3,a8,a6)') cdstatid, kreptype, kvarno, cppcode, cstalt

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE encode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE decode_groupkey (cdkey, &
     & cdstatid, kreptype, kvarno, zppcode, zstalt)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
CHARACTER(LEN=*)  , INTENT(OUT) :: cdstatid
INTEGER(KIND=JPIM), INTENT(OUT) :: kreptype, kvarno
REAL(KIND=JPRB)   , INTENT(OUT) :: zppcode, zstalt


REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=8)  :: cppcode
CHARACTER(LEN=6)  :: cstalt

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

READ(cdkey,'(a8,i6,i3,a8,a6)') cdstatid, kreptype, kvarno, cppcode, cstalt
IF (cppcode/="    NULL".AND.kvarno==110) THEN
  read(cppcode,*) zppcode
ELSE
  zppcode=NMDI
ENDIF
IF (cstalt/="  NULL") THEN
  read(cstalt,*) zstalt
ELSE
  zstalt=RMDI
ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:DECODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE decode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE groupdescr (cdkey, cdescr)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of surface observations data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN)  :: cdkey
CHARACTER(LEN=*), INTENT(OUT) :: cdescr

CHARACTER(LEN=80)  :: cldesc
CHARACTER(LEN=len_statid)   :: clstatid
INTEGER(KIND=JPIM) :: ireptype, ivarno, ilen
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=8)   :: cppcode
CHARACTER(LEN=6)   :: cstalt

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GROUPDESCR',0,ZHOOK_HANDLE)

READ(cdkey,'(a8,i6,i3,a8,a6)') clstatid, ireptype, ivarno, cppcode, cstalt

cldesc(:) = ' '

WRITE(cldesc,'(a,4x,3a,i6,a,i3,4a)') 'SFCOBS', &
          & ' stat='  , clstatid, ' rprt=' , ireptype, &
          & ' varn='  , ivarno  , ' ppcd=' , cppcode , &
          & ' salt='  , cstalt

ilen = LEN(TRIM(cldesc))
IF (LEN(cdescr)<ilen) CALL ABOR1(myname//': Increase string length')

cdescr(1:ilen) = cldesc

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GROUPDESCR',1,ZHOOK_HANDLE)

END SUBROUTINE groupdescr
!-----------------------------------------------------------------------

SUBROUTINE find_groups (cdkeys, kng)

!-----------------------------------------------------------------------
!   find_groups - Find data groups present in ODB requiring VarBC

!   Interface.
!   ----------
!   CALL find_groups (cdkeys, kng)

!       cdkeys(1:kng)    group descriptions

!   Author.
!   -------
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    Implement surface observations

!   Modifications.
!   --------------
!   Dee    Original template               2008/03/01
!   Poli   Surface observations implementation 2010/07/30
!   Poli   Remove subtypes, separate PS and APD 2014/03/24
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: cdkeys(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: kng

CHARACTER(LEN=80)  :: ckey
CHARACTER(LEN=len_statid)   :: clstatid
INTEGER(KIND=JPIM) :: ireptype, ivarno
REAL(KIND=JPRB)    :: zppcode, zstalt
INTEGER(KIND=JPIM) :: is, js, ic, k, iret, info(1)
LOGICAL            :: llf
REAL(KIND=JPRB)    :: zinfo(0)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_groups)'

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',0,ZHOOK_HANDLE)

IF (LBC_SFCOBS) THEN

  WRITE(NULOUT,'(a)') myname//': Looking for surface observations data groups..'

  ! Find all station/subtype combinations
  ! --------------------------------------
  CALL getdb('GETSFCOBSID', 0, iret, info, 0, zinfo, 0, &
            & -1, -1, -1, -1, -1, -1)

  ic = 0
  DO js = 1, NROWS_ROBSU ! Loop through all entries

    ivarno   = NINT(ROBSU(js,MDBVNM))
    ireptype = NINT(ROBSU(js,MDB_REPORTYPE_AT_HDR))
    clstatid(:) = ' '
    clstatid = TRANSFER(ROBSU(js,MDBSID), clstatid)
    zppcode  = ROBSU(js,MDB_PPCODE_AT_CONV_BODY)
    zstalt   = ROBSU(js,MDBALT)

    DO is = 1, size(yconfig) ! Find the right varno

      IF (ivarno/=yconfig(is)%nvarno) CYCLE  ! skip varno that does not apply
      IF (yconfig(is)%nparam<=0) CYCLE       ! skip observations not to be VARBC'd

      ! Make a key
      CALL encode_groupkey (ckey, clstatid, ireptype, ivarno, zppcode, zstalt)

      ! Search earlier groups to see if key was already found
      k=1
      llf=.FALSE.
      DO WHILE (k<=ic.AND.(.NOT.(llf)))
        IF (trim(cdkeys(k))==trim(ckey)) llf=.TRUE.
        k=k+1
      ENDDO

      ! The key was not found, so add it to the list
      IF (.NOT.llf) THEN
        ic = ic + 1
        IF (ic>size(cdkeys)) THEN
          WRITE(NULOUT,'(" Insufficient allocation - increase jpmxngroup: ",i10)') size(cdkeys)
          CALL FLUSH(NULOUT)
          CALL ABOR1(myname//': Insufficient allocation - increase jpmxngroup')
        ENDIF
        cdkeys(ic)(:) = ' '
        cdkeys(ic) = ckey
      ENDIF

    ENDDO

  ENDDO
  kng = ic

  CALL putdb('GETSFCOBSID', 0, iret, info, 0, zinfo, 0)

  WRITE(NULOUT,'(a,i6,a)') myname//': ', kng, ' surface observations data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',1,ZHOOK_HANDLE)

END SUBROUTINE find_groups
!-----------------------------------------------------------------------------

SUBROUTINE get_predictors (cdkey, knparam, &
                         & kpredcs, pparams, ldreset, kcstart, pdfgdep, pqcparms)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: knparam, kcstart
LOGICAL           , INTENT(OUT) :: ldreset
INTEGER(KIND=JPIM), INTENT(OUT) :: kpredcs(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pparams(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep
REAL(KIND=JPRB)   , INTENT(OUT) :: pqcparms(jpmxnqc)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_predictors)'

LOGICAL            :: llmatch
CHARACTER(LEN=len_statid)   :: clstatid
INTEGER(KIND=JPIM) :: ireptype, ivarno, js
REAL(KIND=JPRB)    :: zppcode, zstalt
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_PREDICTORS',0,ZHOOK_HANDLE)

CALL decode_groupkey (cdkey, &
  & clstatid, ireptype, ivarno, zppcode, zstalt)

llmatch = .false.
DO js = 1, size(yconfig)
  IF (yconfig(js)%nvarno==ivarno) THEN
    knparam            = yconfig(js)%nparam
    kpredcs(1:knparam) = yconfig(js)%npredcs(1:knparam)
    pparams(1:knparam) = yconfig(js)%zparams(1:knparam) 
    kcstart            = yconfig(js)%ncstart
    ldreset            = yconfig(js)%lreset
    pdfgdep            = yconfig(js)%dfgdep
    pqcparms(1:jpmxnqc)= yconfig(js)%qcparms(1:jpmxnqc)
    llmatch            = .true.
    EXIT   
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_PREDICTORS',1,ZHOOK_HANDLE)

END SUBROUTINE get_predictors
!-----------------------------------------------------------------------------

SUBROUTINE get_min ( cdkey, knparam, kcount, kbgstdv, pdfgdep )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of surface observations data

!   Author.
!   -------
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    Implement surface observations

!   Modifications.
!   --------------
!   Dee    Original template               2008/03/01
!   Poli   Surface observations implementation 2010/07/30
!   Poli   Remove subtypes, separate PS and APD 2014/03/24
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: knparam
INTEGER(KIND=JPIM), INTENT(IN)  :: kcount
INTEGER(KIND=JPIM), INTENT(OUT) :: kbgstdv
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

INTEGER(KIND=JPIM) :: js, ireptype, ivarno, ibg_eqv_obs
CHARACTER(LEN=len_statid) :: clstatid
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: zppcode, zstalt, zcycles_per_day
LOGICAL            :: llmatch

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_MIN',0,ZHOOK_HANDLE)

! how many times the length of the 4dvar window in 24 hours
zcycles_per_day = 1440._JPRB/(REAL(NTFMAR,JPRB)-REAL(NTBMAR,JPRB))

CALL decode_groupkey (cdkey, &
  & clstatid, ireptype, ivarno, zppcode, zstalt)

llmatch = .false.    
DO js = 1, size(yconfig)
  IF (yconfig(js)%nvarno==ivarno) THEN
    ! the equivalent number of obs is the number of days specified in yconfig
    ! multiplied by the number of analysis cycles per day
    ! multiplied by the number of observations per analysis cycle
    ibg_eqv_obs = NINT(REAL(yconfig(js)%nbgstdv_ndays*kcount,JPRB) * &
                   &  zcycles_per_day)
    ! then we take the larger of the two #eqv obs:
    !  - specified in number of days
    !  - specified in number analysis cycles
    kbgstdv = MAX( ibg_eqv_obs, yconfig(js)%nbgstdv_min )
    pdfgdep = yconfig(js)%dfgdep
    llmatch = .true.
    EXIT
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_MIN',1,ZHOOK_HANDLE)

END SUBROUTINE get_min
!-----------------------------------------------------------------------------

SUBROUTINE set_varbcix (cdkeys, kix, kng)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    Implement surface observations

!   Modifications.
!   --------------
!   Dee    Original template               2008/03/01
!   Poli   Surface observations implementation 2010/07/30
!   Poli   Remove subtypes, separate PS and APD 2014/03/24
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kng
INTEGER(KIND=JPIM), INTENT(IN) :: kix(kng)
CHARACTER(LEN=*)  , INTENT(IN) :: cdkeys(kng)

CHARACTER(LEN=80)  :: ckey
INTEGER(KIND=JPIM) :: iret, ilen, jg, info(1), jobs, ibody
INTEGER(KIND=JPIM) :: ireptype, ivarno
CHARACTER (LEN=len_statid) :: clstatid
REAL(KIND=JPRB)    :: zppcode, zstalt
REAL(KIND=JPRB)    :: zinfo(0), ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:SET_VARBCIX',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_SFCOBS',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ilen = iret

DO jg = 1, kng
  DO jobs = 1, ilen
    IF (MLNKH2B(jobs+1) > MLNKH2B(jobs)) THEN
      DO ibody=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
        IF (ROBODY(ibody,MDBVAR)/=RMDI) THEN
          ivarno   = NINT(ROBODY(ibody,MDBVNM))
          ireptype = NINT(ROBHDR(jobs,MDB_REPORTYPE_AT_HDR))
          clstatid(:) = ' '
          clstatid = TRANSFER(ROBHDR(jobs,MDBSID), clstatid)
          zppcode  = ROBODY(ibody,MDB_PPCODE_AT_CONV_BODY)
          zstalt   = ROBHDR(jobs,MDBALT)
          CALL encode_groupkey (ckey, clstatid, ireptype, ivarno, zppcode, zstalt)
          IF (trim(cdkeys(jg))==trim(ckey)) &
           &  ROBODY(ibody,MDB_VARBC_IX_AT_BODY) = kix(jg)
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

CALL PUTDB('VARBC_SFCOBS',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:SET_VARBCIX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE set_varbcix
!-----------------------------------------------------------------------------

END MODULE VARBC_SFCOBS
