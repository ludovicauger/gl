MODULE VARBC_SFCOBS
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

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMLUN    , ONLY : NULOUT, NULNAM
USE YOMANCS   , ONLY : RMDI, NMDI
USE YOMMKODB  , ONLY : NTBMAR, NTFMAR
USE VARBC_PRED, ONLY : NPREDCS_SFCOBS, NQCPARMS
USE VARBC_TABLE, ONLY: CSTART_ZERO
USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_SFCOBS, LBC_SFCOBS_PS, LBC_SFCOBS_APD, LCOLDSTART_SFCOBS
PUBLIC VARBC_SFCOBS_CONFIG, VARBC_SFCOBS_GROUPS
PUBLIC VARBC_SFCOBS_VARBCIX, VARBC_SFCOBS_PRED
PUBLIC VARBC_SFCOBS_MIN, VARBC_SFCOBS_GROUPDESCR

INTERFACE VARBC_SFCOBS_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_SFCOBS_CONFIG

INTERFACE VARBC_SFCOBS_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_SFCOBS_GROUPS

INTERFACE VARBC_SFCOBS_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_SFCOBS_GROUPDESCR

INTERFACE VARBC_SFCOBS_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_SFCOBS_PRED

INTERFACE VARBC_SFCOBS_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_SFCOBS_VARBCIX

INTERFACE VARBC_SFCOBS_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_SFCOBS_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_SFCOBS'

! -------------------------------------------------


! Table for available statid/reportype/varno/ppcode/stalt
! -------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: LEN_STATID = 8   ! length of station id string in ODB

INTEGER(KIND=JPIM), PARAMETER :: JPMXNP = SIZE(NPREDCS_SFCOBS) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: JPMXNQC = NQCPARMS ! max number of quality control parameters

! Table for settings, by varno only
! ---------------------------------
TYPE TYPE_CONFIG
  CHARACTER(LEN=20)  :: NAME              ! configuration name
  INTEGER(KIND=JPIM) :: NVARNO            ! variable number
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNP)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNP)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNP)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: QCPARMS(JPMXNQC)  ! quality control parameters
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV_NDAYS     ! minimum #days for bkg constraint
  INTEGER(KIND=JPIM) :: NBGSTDV_MIN       ! minimum eqv #obs for bkg constraint
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLMODE            ! flag for mode correction
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(TYPE_CONFIG)  :: YCONFIG(1:2)        ! PS and APD
LOGICAL            :: LBC_SFCOBS, &
                    & LBC_SFCOBS_PS,        LBC_SFCOBS_APD, &
                    & LCOLDSTART_SFCOBS, &
                    & LCONST_PS,            LCONST_APD, &
                    & LMODE_PS,             LMODE_APD
INTEGER(KIND=JPIM) :: NBG_SFCOBS_MIN_PS,    NBG_SFCOBS_MIN_APD, &
                    & NBG_SFCOBS_NDAYS_PS,  NBG_SFCOBS_NDAYS_APD

NAMELIST /NAMVARBC_SFCOBS/ YCONFIG, &
                    & LBC_SFCOBS_PS,        LBC_SFCOBS_APD, &
                    & LCOLDSTART_SFCOBS, &
                    & LCONST_PS,            LCONST_APD, &
                    & LMODE_PS,             LMODE_APD, &
                    & NBG_SFCOBS_MIN_PS,    NBG_SFCOBS_MIN_APD, &
                    & NBG_SFCOBS_NDAYS_PS,  NBG_SFCOBS_NDAYS_APD
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE CONFIG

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

INTEGER(KIND=JPIM) :: IC
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') myname//': Configuring surface observations VarBC'

IC = 0

IC = IC + 1
YCONFIG(IC)%NAME          = 'PS'
YCONFIG(IC)%NVARNO        = 110
YCONFIG(IC)%NPARAM        = 1
YCONFIG(IC)%NPREDCS(:)    = NPREDCS_SFCOBS   ! available predictors for surface observations
YCONFIG(IC)%ZPARAMS(:)    = RMDI         ! a priori parameter estimates
YCONFIG(IC)%DFGDEP        = 3000._JPRB   ! histogram range +/- 15 hPa
YCONFIG(IC)%QCPARMS       = (/99999.0_JPRB,3000.0_JPRB/)  ! quality control parameters
YCONFIG(IC)%NCSTART       = CSTART_ZERO  ! cold start option
YCONFIG(IC)%LRESET        = .FALSE.      ! force reset

IC = IC + 1
YCONFIG(IC)%NAME          = 'APD'
YCONFIG(IC)%NVARNO        = 128
YCONFIG(IC)%NPARAM        = 1
YCONFIG(IC)%NPREDCS(:)    = NPREDCS_SFCOBS   ! available predictors for surface observations
YCONFIG(IC)%ZPARAMS(:)    = RMDI         ! a priori parameter estimates
YCONFIG(IC)%DFGDEP        = 0.100_JPRB   ! histogram range +/- 0.5 m
YCONFIG(IC)%QCPARMS       = (/99999.0_JPRB,0.100_JPRB/)  ! quality control parameters
YCONFIG(IC)%NCSTART       = CSTART_ZERO  ! cold start option
YCONFIG(IC)%LRESET        = .FALSE.      ! force reset

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_SFCOBS = .FALSE. ! If this is true, then force cold-start for all SFCOBS varnos (PS and APD)

! Switches by variable number:
! ------------------
LBC_SFCOBS_PS  = .FALSE. ! If this is false then no variational bias correction for PS
LBC_SFCOBS_APD = .FALSE. ! If this is false then no variational bias correction for APD

! All parameters constant:
! -----------------------
LCONST_PS  = .FALSE.
LCONST_APD = .FALSE.

! Correct mode rather than mean:
! -----------------------------
LMODE_PS  = .FALSE.
LMODE_APD = .FALSE.

! Equivalent number of obs for doing half the work
! ------------------------------------------------
NBG_SFCOBS_MIN_PS  = 6
NBG_SFCOBS_MIN_APD = 6

! Or, minimum number of days
! --------------------------
NBG_SFCOBS_NDAYS_PS  = 10
NBG_SFCOBS_NDAYS_APD = 10

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)
      
! mapping between PS/APD and the various configurations
!------------------------------------------------------
IC = 0
IC = IC + 1
IF (.NOT. (LBC_SFCOBS_PS))  YCONFIG(IC)%NPARAM = 0    
YCONFIG(IC)%NBGSTDV_NDAYS = NBG_SFCOBS_NDAYS_PS
YCONFIG(IC)%NBGSTDV_MIN   = NBG_SFCOBS_MIN_PS
YCONFIG(IC)%LLCONST(:)    = LCONST_PS
YCONFIG(IC)%LLMODE        = LMODE_PS
IC = IC + 1
IF (.NOT. (LBC_SFCOBS_APD)) YCONFIG(IC)%NPARAM = 0
YCONFIG(IC)%NBGSTDV_NDAYS = NBG_SFCOBS_NDAYS_APD
YCONFIG(IC)%NBGSTDV_MIN   = NBG_SFCOBS_MIN_APD
YCONFIG(IC)%LLCONST(:)    = LCONST_APD
YCONFIG(IC)%LLMODE        = LMODE_APD

! Override settings for individual predictors: (yconfig)
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)

LBC_SFCOBS = LBC_SFCOBS_PS .OR. LBC_SFCOBS_APD

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE CONFIG
!-----------------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY (CDKEY, &
  & CDSTATID, KREPTYPE, KVARNO, ZPPCODE, ZSTALT)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY
CHARACTER(LEN=*)  , INTENT(IN)  :: CDSTATID
INTEGER(KIND=JPIM), INTENT(IN)  :: KREPTYPE, KVARNO
REAL(KIND=JPRB)   , INTENT(IN)  :: ZPPCODE, ZSTALT

REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=8)  :: CPPCODE
CHARACTER(LEN=6)  :: CSTALT

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

IF (ZPPCODE/=NMDI.AND.KVARNO==110) THEN
  WRITE(CPPCODE,'(i8)') NINT(ZPPCODE)
ELSE
  CPPCODE="    NULL"
ENDIF
IF (ZSTALT/=RMDI) THEN
  WRITE(CSTALT,'(i6)') NINT(ZSTALT)
ELSE
  CSTALT="  NULL"
ENDIF
WRITE(CDKEY,'(a8,i6,i3,a8,a6)') CDSTATID, KREPTYPE, KVARNO, CPPCODE, CSTALT

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE DECODE_GROUPKEY (CDKEY, &
     & CDSTATID, KREPTYPE, KVARNO, ZPPCODE, ZSTALT)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
CHARACTER(LEN=*)  , INTENT(OUT) :: CDSTATID
INTEGER(KIND=JPIM), INTENT(OUT) :: KREPTYPE, KVARNO
REAL(KIND=JPRB)   , INTENT(OUT) :: ZPPCODE, ZSTALT


REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=8)  :: CPPCODE
CHARACTER(LEN=6)  :: CSTALT

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

READ(CDKEY,'(a8,i6,i3,a8,a6)') CDSTATID, KREPTYPE, KVARNO, CPPCODE, CSTALT
IF (CPPCODE/="    NULL".AND.KVARNO==110) THEN
  READ(CPPCODE,*) ZPPCODE
ELSE
  ZPPCODE=NMDI
ENDIF
IF (CSTALT/="  NULL") THEN
  READ(CSTALT,*) ZSTALT
ELSE
  ZSTALT=RMDI
ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:DECODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE DECODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of surface observations data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

CHARACTER(LEN=80)  :: CLDESC
CHARACTER(LEN=LEN_STATID)   :: CLSTATID
INTEGER(KIND=JPIM) :: IREPTYPE, IVARNO, ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=8)   :: CPPCODE
CHARACTER(LEN=6)   :: CSTALT

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GROUPDESCR',0,ZHOOK_HANDLE)

READ(CDKEY,'(a8,i6,i3,a8,a6)') CLSTATID, IREPTYPE, IVARNO, CPPCODE, CSTALT

CLDESC(:) = ' '

WRITE(CLDESC,'(a,4x,3a,i6,a,i3,4a)') 'SFCOBS', &
          & ' stat='  , CLSTATID, ' rprt=' , IREPTYPE, &
          & ' varn='  , IVARNO  , ' ppcd=' , CPPCODE , &
          & ' salt='  , CSTALT

ILEN = LEN(TRIM(CLDESC))
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GROUPDESCR',1,ZHOOK_HANDLE)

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
!   Dick Dee (ECMWF)     Original module template
!   Paul Poli (ECMWF)    Implement surface observations

!   Modifications.
!   --------------
!   Dee    Original template               2008/03/01
!   Poli   Surface observations implementation 2010/07/30
!   Poli   Remove subtypes, separate PS and APD 2014/03/24
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEYS(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KNG

CHARACTER(LEN=80)  :: CKEY
CHARACTER(LEN=LEN_STATID)   :: CLSTATID
INTEGER(KIND=JPIM) :: IREPTYPE, IVARNO
REAL(KIND=JPRB)    :: ZPPCODE, ZSTALT
INTEGER(KIND=JPIM) :: IS, JS, IC, K, IRET, INFO(1)
LOGICAL            :: LLF
REAL(KIND=JPRB)    :: ZINFO(0)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_groups)'

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',0,ZHOOK_HANDLE)

IF (LBC_SFCOBS) THEN

  WRITE(NULOUT,'(a)') myname//': Looking for surface observations data groups..'

  ! Find all station/subtype combinations
  ! --------------------------------------
  CALL GETDB('GETSFCOBSID', 0, IRET, INFO, 0, ZINFO, 0, &
            & -1, -1, -1, -1, -1, -1)

  IC = 0
  DO JS = 1, NROWS_ROBSU ! Loop through all entries

    IVARNO   = NINT(ROBSU(JS,MDBVNM))
    IREPTYPE = NINT(ROBSU(JS,MDB_REPORTYPE_AT_HDR))
    CLSTATID(:) = ' '
    CLSTATID = TRANSFER(ROBSU(JS,MDBSID), CLSTATID)
    ZPPCODE  = ROBSU(JS,MDB_PPCODE_AT_CONV_BODY)
    ZSTALT   = ROBSU(JS,MDBALT)

    DO IS = 1, SIZE(YCONFIG) ! Find the right varno

      IF (IVARNO/=YCONFIG(IS)%NVARNO) CYCLE  ! skip varno that does not apply
      IF (YCONFIG(IS)%NPARAM<=0) CYCLE       ! skip observations not to be VARBC'd

      ! Make a key
      CALL ENCODE_GROUPKEY (CKEY, CLSTATID, IREPTYPE, IVARNO, ZPPCODE, ZSTALT)

      ! Search earlier groups to see if key was already found
      K=1
      LLF=.FALSE.
      DO WHILE (K<=IC.AND.(.NOT.(LLF)))
        IF (TRIM(CDKEYS(K))==TRIM(CKEY)) LLF=.TRUE.
        K=K+1
      ENDDO

      ! The key was not found, so add it to the list
      IF (.NOT.LLF) THEN
        IC = IC + 1
        IF (IC>SIZE(CDKEYS)) THEN
          WRITE(NULOUT,'(" Insufficient allocation - increase jpmxngroup: ",i10)') size(cdkeys)
          CALL FLUSH(NULOUT)
          CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxngroup')
        ENDIF
        CDKEYS(IC)(:) = ' '
        CDKEYS(IC) = CKEY
      ENDIF

    ENDDO

  ENDDO
  KNG = IC

  CALL PUTDB('GETSFCOBSID', 0, IRET, INFO, 0, ZINFO, 0)

  WRITE(NULOUT,'(a,i6,a)') myname//': ', kng, ' surface observations data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',1,ZHOOK_HANDLE)

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE GET_PREDICTORS (CDKEY, KNPARAM, &
                         & KPREDCS, PPARAMS, LDRESET, KCSTART, PDFGDEP, PQCPARMS)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KNPARAM, KCSTART
LOGICAL           , INTENT(OUT) :: LDRESET
INTEGER(KIND=JPIM), INTENT(OUT) :: KPREDCS(JPMXNP)
REAL(KIND=JPRB)   , INTENT(OUT) :: PPARAMS(JPMXNP)
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP
REAL(KIND=JPRB)   , INTENT(OUT) :: PQCPARMS(JPMXNQC)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_predictors)'

LOGICAL            :: LLMATCH
CHARACTER(LEN=LEN_STATID)   :: CLSTATID
INTEGER(KIND=JPIM) :: IREPTYPE, IVARNO, JS
REAL(KIND=JPRB)    :: ZPPCODE, ZSTALT
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_PREDICTORS',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, &
  & CLSTATID, IREPTYPE, IVARNO, ZPPCODE, ZSTALT)

LLMATCH = .FALSE.
DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NVARNO==IVARNO) THEN
    KNPARAM            = YCONFIG(JS)%NPARAM
    KPREDCS(1:KNPARAM) = YCONFIG(JS)%NPREDCS(1:KNPARAM)
    PPARAMS(1:KNPARAM) = YCONFIG(JS)%ZPARAMS(1:KNPARAM) 
    KCSTART            = YCONFIG(JS)%NCSTART
    LDRESET            = YCONFIG(JS)%LRESET
    PDFGDEP            = YCONFIG(JS)%DFGDEP
    PQCPARMS(1:JPMXNQC)= YCONFIG(JS)%QCPARMS(1:JPMXNQC)
    LLMATCH            = .TRUE.
    EXIT   
  ENDIF
ENDDO

IF (.NOT. LLMATCH) CALL ABOR1(MYNAME//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_PREDICTORS',1,ZHOOK_HANDLE)

END SUBROUTINE GET_PREDICTORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, KCOUNT, KBGSTDV, PDFGDEP )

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

CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KNPARAM
INTEGER(KIND=JPIM), INTENT(IN)  :: KCOUNT
INTEGER(KIND=JPIM), INTENT(OUT) :: KBGSTDV
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP

INTEGER(KIND=JPIM) :: JS, IREPTYPE, IVARNO, IBG_EQV_OBS
CHARACTER(LEN=LEN_STATID) :: CLSTATID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZPPCODE, ZSTALT, ZCYCLES_PER_DAY
LOGICAL            :: LLMATCH

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_MIN',0,ZHOOK_HANDLE)

! how many times the length of the 4dvar window in 24 hours
ZCYCLES_PER_DAY = 1440._JPRB/(REAL(NTFMAR,JPRB)-REAL(NTBMAR,JPRB))

CALL DECODE_GROUPKEY (CDKEY, &
  & CLSTATID, IREPTYPE, IVARNO, ZPPCODE, ZSTALT)

LLMATCH = .FALSE.    
DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NVARNO==IVARNO) THEN
    ! the equivalent number of obs is the number of days specified in yconfig
    ! multiplied by the number of analysis cycles per day
    ! multiplied by the number of observations per analysis cycle
    IBG_EQV_OBS = NINT(REAL(YCONFIG(JS)%NBGSTDV_NDAYS*KCOUNT,JPRB) * &
                   &  ZCYCLES_PER_DAY)
    ! then we take the larger of the two #eqv obs:
    !  - specified in number of days
    !  - specified in number analysis cycles
    KBGSTDV = MAX( IBG_EQV_OBS, YCONFIG(JS)%NBGSTDV_MIN )
    PDFGDEP = YCONFIG(JS)%DFGDEP
    LLMATCH = .TRUE.
    EXIT
  ENDIF
ENDDO

IF (.NOT. LLMATCH) CALL ABOR1(MYNAME//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_MIN',1,ZHOOK_HANDLE)

END SUBROUTINE GET_MIN
!-----------------------------------------------------------------------------

SUBROUTINE SET_VARBCIX (CDKEYS, KIX, KNG)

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

INTEGER(KIND=JPIM), INTENT(IN) :: KNG
INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG)
CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

CHARACTER(LEN=80)  :: CKEY
INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS, IBODY
INTEGER(KIND=JPIM) :: IREPTYPE, IVARNO
CHARACTER (LEN=LEN_STATID) :: CLSTATID
REAL(KIND=JPRB)    :: ZPPCODE, ZSTALT
REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:SET_VARBCIX',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_SFCOBS',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET

DO JG = 1, KNG
  DO JOBS = 1, ILEN
    IF (MLNKH2B(JOBS+1) > MLNKH2B(JOBS)) THEN
      DO IBODY=MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF (ROBODY(IBODY,MDBVAR)/=RMDI) THEN
          IVARNO   = NINT(ROBODY(IBODY,MDBVNM))
          IREPTYPE = NINT(ROBHDR(JOBS,MDB_REPORTYPE_AT_HDR))
          CLSTATID(:) = ' '
          CLSTATID = TRANSFER(ROBHDR(JOBS,MDBSID), CLSTATID)
          ZPPCODE  = ROBODY(IBODY,MDB_PPCODE_AT_CONV_BODY)
          ZSTALT   = ROBHDR(JOBS,MDBALT)
          CALL ENCODE_GROUPKEY (CKEY, CLSTATID, IREPTYPE, IVARNO, ZPPCODE, ZSTALT)
          IF (TRIM(CDKEYS(JG))==TRIM(CKEY)) &
           &  ROBODY(IBODY,MDB_VARBC_IX_AT_BODY) = KIX(JG)
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

CALL PUTDB('VARBC_SFCOBS',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:SET_VARBCIX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_SFCOBS
