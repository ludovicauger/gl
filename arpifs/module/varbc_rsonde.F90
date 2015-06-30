MODULE VARBC_RSONDE

!-----------------------------------------------------------------------
!   VARBC_RSONDE - Module for variational bias correction temperature (later: wind)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (rsonde data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMLUN    , ONLY : NULOUT, NULNAM
USE VARBC_PRED, ONLY : NPREDCS_RSONDE
USE VARBC_TABLE, ONLY: CSTART_ZERO
USE YOMANCS   , ONLY : RMDI
USE YOMMKODB  , ONLY : NTBMAR, NTFMAR

USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_RSONDE,LCOLDSTART_RSONDE
PUBLIC VARBC_RSONDE_CONFIG, VARBC_RSONDE_GROUPS
PUBLIC VARBC_RSONDE_VARBCIX, VARBC_RSONDE_PRED
PUBLIC VARBC_RSONDE_MIN, VARBC_RSONDE_GROUPDESCR

INTERFACE VARBC_RSONDE_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_RSONDE_CONFIG

INTERFACE VARBC_RSONDE_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_RSONDE_GROUPS

INTERFACE VARBC_RSONDE_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_RSONDE_GROUPDESCR

INTERFACE VARBC_RSONDE_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_RSONDE_PRED

INTERFACE VARBC_RSONDE_VARBCIX
  MODULE PROCEDURE SET_VARBCIX 
END INTERFACE VARBC_RSONDE_VARBCIX

INTERFACE VARBC_RSONDE_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_RSONDE_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_RSONDE'

INTEGER(KIND=JPIM), PARAMETER :: JPMXNP = SIZE(NPREDCS_RSONDE) ! max number of parameters per group

! Table for settings by instrument
! --------------------------------
TYPE TYPE_CONFIG
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNP)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNP)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNP)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range 
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV_NDAYS     ! eqv #obs days for background constraint
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLMODE            ! flag for mode correction
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------

TYPE(TYPE_CONFIG)  :: YCONFIG
LOGICAL            :: LBC_RSONDE,LCOLDSTART_RSONDE
INTEGER(KIND=JPIM) :: NBG_NDAYS_RSONDE
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LMODE              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: NCSTART_RSONDE     ! Global cold start configuration

NAMELIST /NAMVARBC_RSONDE/ YCONFIG                   , &
                      & LCOLDSTART_RSONDE            , &
                      & LBC_RSONDE, NBG_NDAYS_RSONDE , &
                      & LCONST, LMODE, NCSTART_RSONDE

!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE CONFIG
!-----------------------------------------------------------------------
!   config - Configure VarBC for rsonde data

!   Interface.
!   ----------
!   CALL config

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

  REAL(KIND=JPRB)             :: ZHOOK_HANDLE
  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:CONFIG',0,ZHOOK_HANDLE)

  WRITE(NULOUT,'(/,a)') myname//': Configuring rsonde VarBC'

! Default settings:
! -----------------
  LBC_RSONDE        = .TRUE.          ! If false do not apply radiosonde bias correction
  NBG_NDAYS_RSONDE  =  10             ! Background constraint in number of days
  LCONST            = .FALSE.         ! If true  keep all VarBC parameters fixed
  LMODE             = .FALSE.         ! Correct mode rather than mean
  LCOLDSTART_RSONDE = .FALSE.         ! If this is true, then force cold-start
  NCSTART_RSONDE    = CSTART_ZERO     ! Cold start option


! Overwrite defaults at will via the namelist
! -------------------------------------------
  WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_RSONDE, first iteration'
  CALL POSNAM(NULNAM,'NAMVARBC_RSONDE')
  READ(NULNAM,NAMVARBC_RSONDE)

  YCONFIG%NPARAM        = SIZE(NPREDCS_RSONDE)
  YCONFIG%NPREDCS(:)    = NPREDCS_RSONDE
  YCONFIG%ZPARAMS(:)    = 0.0_JPRB         ! a priori parameter estimates
  YCONFIG%LLCONST(:)    = LCONST           ! keep this parameter fixed
  YCONFIG%NCSTART       = NCSTART_RSONDE   ! cold start from 0
  YCONFIG%NBGSTDV_NDAYS = NBG_NDAYS_RSONDE ! background constraint
  YCONFIG%LLMODE        = LMODE            ! correct mode of pdf, rather than mean
  YCONFIG%DFGDEP        = 20.0_JPRB

  IF (.NOT. LBC_RSONDE ) YCONFIG%NPARAM = 0

  WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_RSONDE, second iteration'
  CALL POSNAM(NULNAM,'NAMVARBC_RSONDE')
  READ(NULNAM,NAMVARBC_RSONDE)

  IF (.NOT. LBC_RSONDE) WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class RSONDE'


  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:CONFIG',1,ZHOOK_HANDLE)
END SUBROUTINE CONFIG
!-----------------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY(CDKEY, CDSTATID, KRTYPE, KSONDE)
!-----------------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of rsonde data
!-----------------------------------------------------------------------
  CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY 
  CHARACTER(LEN=8)  , INTENT( IN) :: CDSTATID
  INTEGER(KIND=JPIM), INTENT( IN) :: KRTYPE
  INTEGER(KIND=JPIM), INTENT( IN) :: KSONDE

  REAL(KIND=JPRB)             :: ZHOOK_HANDLE
  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

  WRITE(CDKEY,'("temp ",i5.5," ",a8)') KRTYPE,TRIM(CDSTATID)

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)
END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)
!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of radiosonde data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
  CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
  CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

  REAL(KIND=JPRB)             :: ZHOOK_HANDLE
  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GROUPDESCR',0,ZHOOK_HANDLE)

  CDESCR(:) = ' '
  WRITE(CDESCR,'(a,x,2a)') 'rsonde', TRIM(CDKEY)

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GROUPDESCR',1,ZHOOK_HANDLE)
END SUBROUTINE GROUPDESCR
!-----------------------------------------------------------------------

SUBROUTINE FIND_GROUPS (CDKEYS, KNG)
!-----------------------------------------------------------------------
!   find_groups - Find data groups present in ODB requiring VarBC

!   Interface.
!   ----------
!   CALL find_groups (cdkeys, kng)

!       cdkeys(1:kng)    group descriptions

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

  CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEYS(:)
  INTEGER(KIND=JPIM), INTENT(OUT) :: KNG

  REAL(KIND=JPRB)              :: ZHOOK_HANDLE,ZINFO(0)
  CHARACTER(LEN=*), PARAMETER  :: MYNAME = MODNAME//' (find_groups)'
  CHARACTER(LEN=8)             :: CLSTATID
  CHARACTER(LEN=80)            :: CLKEY
  INTEGER(KIND=JPIM)           :: ISONDE, IRTYPE, IRET, INFO(1), I,J,IC

#include "openmp_obs.h"
  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:FIND_GROUPS',0,ZHOOK_HANDLE)
  WRITE(NULOUT,'(a)') myname//': Looking for radiosonde data groups..'

  CALL GETDB('GETRSONDEID', 0, iret, info, 0, zinfo, 0, -1, -1, -1, -1, -1, -1)
  IC = 0
  DO J = 1, NROWS_ROBSU
    CLSTATID = TRANSFER(ROBSU(J,MDBSID       ), CLSTATID)
    IRTYPE   = ROBSU(J,MDB_REPORTYPE_AT_HDR)
    ISONDE   = ROBSU(J,MDB_SONDE_TYPE_AT_CONV)
    CALL ENCODE_GROUPKEY(CLKEY,CLSTATID,IRTYPE,ISONDE)

    DO I=1,IC                               ! Do we have this group already?
       IF (TRIM(CDKEYS(I))==TRIM(CLKEY)) EXIT
    ENDDO
    IF (I<=IC) WRITE(*,*)'VARBC_RSONDE:FIND_GROUPS, found group already: ',TRIM(CLKEY)
    IF (I<=IC) CYCLE                        ! Yes we do

    IC=IC+1                                 ! No, we do not
    CDKEYS(IC)=TRIM(CLKEY)
  ENDDO
  KNG = IC
  CALL PUTDB('GETRSONDEID', 0, iret, info, 0, zinfo, 0)

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:FIND_GROUPS',1,ZHOOK_HANDLE)
END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE GET_PREDICTORS (CDKEY, KNPARAM, &
                         & KPREDCS, PPARAMS, LDRESET, KCSTART, PDFGDEP)
!-----------------------------------------------------------------------
! Return list of predictors, a-priori parameter values, ..

  CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
  INTEGER(KIND=JPIM), INTENT(OUT) :: KNPARAM, KCSTART
  LOGICAL           , INTENT(OUT) :: LDRESET
  INTEGER(KIND=JPIM), INTENT(OUT) :: KPREDCS(JPMXNP)
  REAL(KIND=JPRB)   , INTENT(OUT) :: PPARAMS(JPMXNP)
  REAL(KIND=JPRB)   , INTENT(INOUT) :: PDFGDEP

  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_predictors)'

  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GET_PREDICTORS',0,ZHOOK_HANDLE)

  KNPARAM            = YCONFIG%NPARAM
  KPREDCS(1:KNPARAM) = YCONFIG%NPREDCS(1:KNPARAM)
  PPARAMS(1:KNPARAM) = YCONFIG%ZPARAMS(1:KNPARAM)
  KCSTART            = YCONFIG%NCSTART
  LDRESET            = YCONFIG%LRESET
  PDFGDEP            = YCONFIG%DFGDEP

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GET_PREDICTORS',1,ZHOOK_HANDLE)
END SUBROUTINE GET_PREDICTORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, KCOUNT, KBGSTDV, PDFGDEP )
!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular
!             group of rsonde data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

  CHARACTER(LEN=*)  , INTENT( IN) :: CDKEY
  INTEGER(KIND=JPIM), INTENT( IN) :: KNPARAM
  INTEGER(KIND=JPIM), INTENT(IN)  :: KCOUNT
  INTEGER(KIND=JPIM), INTENT(OUT) :: KBGSTDV
  REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP

  REAL(KIND=JPRB)             :: ZHOOK_HANDLE, ZCYCLES_PER_DAY
  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GET_MIN',0,ZHOOK_HANDLE)

! how many times the length of the 4dvar window in 24 hours
  ZCYCLES_PER_DAY = 1440._JPRB/(REAL(NTFMAR,JPRB)-REAL(NTBMAR,JPRB))

  KBGSTDV = NINT(REAL(YCONFIG%NBGSTDV_NDAYS*KCOUNT,JPRB) * ZCYCLES_PER_DAY)
  PDFGDEP = YCONFIG%DFGDEP

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:GET_MIN',1,ZHOOK_HANDLE)

END SUBROUTINE GET_MIN
!-----------------------------------------------------------------------

SUBROUTINE SET_VARBCIX (CDKEYS, KIX, KNG)
!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG), KNG
  CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

  INTEGER(KIND=JPIM) :: ILEN, JG, INFO(1), JOBS, IBODY, IRTYPE, ISONDE
  CHARACTER(LEN=8)   :: CLSTATID
  CHARACTER(LEN=80)  :: CLKEY
  REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE

  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'

#include "openmp_obs.h"

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:SET_VARBCIX',0,ZHOOK_HANDLE)

  WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

  CALL GETDB('VARBC_RSONDE',0,ilen,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)
  DO JOBS = 1, ILEN
      DO IBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
        IF (ROBODY(IBODY,MDBVAR)==RMDI ) CYCLE

        CLSTATID = TRANSFER(ROBHDR(JOBS,MDBSID), CLSTATID)
        IRTYPE   = ROBHDR(JOBS,MDB_REPORTYPE_AT_HDR)
        ISONDE   = ROBHDR(JOBS,MDB_SONDE_TYPE_AT_CONV)
        CALL ENCODE_GROUPKEY(CLKEY,CLSTATID,IRTYPE,ISONDE)

        DO JG = 1, KNG ! Loop over groups
           IF ( TRIM(CLKEY)==TRIM(CDKEYS(JG)) ) EXIT
        ENDDO
        IF(JG>KNG) CYCLE   ! No matching group was found; should NOT happen, though
  
        ROBODY(IBODY,MDB_VARBC_IX_AT_BODY) = KIX(JG)
      ENDDO
  ENDDO
  CALL PUTDB('VARBC_RSONDE',0,ilen,info,0,zinfo,0)

  IF (LHOOK) CALL DR_HOOK('VARBC_RSONDE:SET_VARBCIX',1,ZHOOK_HANDLE)
END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_RSONDE
