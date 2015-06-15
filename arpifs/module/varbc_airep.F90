MODULE VARBC_AIREP
!-----------------------------------------------------------------------
!   VARBC_AIREP - Module for variational bias correction (temperature)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (AIREP data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   Paul Poli   2011/03/03  Specify quality control parameters, airep-only coldstart
!   B Ingleby   2014/08/26  Add ACARSmr and TAMDAR
!------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMLUN    , ONLY : NULOUT, NULNAM
USE VARBC_PRED, ONLY : NPREDCS_AIREP, NQCPARMS
USE VARBC_TABLE, ONLY: CSTART_ZERO

USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_AIREP, LCOLDSTART_AIREP
PUBLIC VARBC_AIREP_CONFIG, VARBC_AIREP_GROUPS
PUBLIC VARBC_AIREP_VARBCIX, VARBC_AIREP_PRED
PUBLIC VARBC_AIREP_MIN, VARBC_AIREP_GROUPDESCR

INTERFACE VARBC_AIREP_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_AIREP_CONFIG

INTERFACE VARBC_AIREP_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_AIREP_GROUPS

INTERFACE VARBC_AIREP_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_AIREP_GROUPDESCR

INTERFACE VARBC_AIREP_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_AIREP_PRED

INTERFACE VARBC_AIREP_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_AIREP_VARBCIX

INTERFACE VARBC_AIREP_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_AIREP_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_AIREP'

! Table for available satellite/sensor combinations 
! -------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: LEN_STATID = 8   ! length of station id string in ODB
TYPE TYPE_SENSORS
  CHARACTER(LEN=LEN_STATID) :: CCSTATID 
  INTEGER(KIND=JPIM) :: NSENSOR 
END TYPE TYPE_SENSORS

INTEGER(KIND=JPIM), PARAMETER :: JPMXNS = 10000   ! max number of sat/sensor combinations
TYPE(TYPE_SENSORS) :: YSENSORS(1:JPMXNS)

INTEGER(KIND=JPIM), PARAMETER :: JPMXNP = SIZE(NPREDCS_AIREP) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: JPMXNQC = NQCPARMS ! max number of quality control parameters

! Table for settings by instrument
! --------------------------------
TYPE TYPE_CONFIG
  CHARACTER(LEN=20)  :: NAME              ! instrument name
  INTEGER(KIND=JPIM) :: NSENSOR           ! sensor id (=codetype)
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNP)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNP)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNP)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: QCPARMS(JPMXNQC)  ! quality control parameters
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV           ! eqv #obs for background constraint
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLMODE            ! flag for mode correction
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(TYPE_CONFIG)  :: YCONFIG(1:6)
LOGICAL            :: LBC_AIREP, LCOLDSTART_AIREP
LOGICAL            :: LBC_AIRCT, LBC_CODAR, LBC_COLBA, LBC_AMDAR, LBC_ACARS, &
                    & LBC_TAMDR
INTEGER(KIND=JPIM) :: NBG_AIRCT, NBG_CODAR, NBG_COLBA, NBG_AMDAR, NBG_ACARS, &
                    & NBG_TAMDR
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LMODE              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: NCSTART_AIREP      ! Global cold start configuration

NAMELIST /NAMVARBC_AIREP/ YCONFIG, &
                      & LBC_AIREP, &
                      & LCOLDSTART_AIREP, &
                      & LBC_AIRCT, LBC_CODAR, LBC_COLBA, LBC_AMDAR, LBC_ACARS, &
                      & NBG_AIRCT, NBG_CODAR, NBG_COLBA, NBG_AMDAR, NBG_ACARS, &
                      & LBC_TAMDR, NBG_TAMDR, &
                      & LCONST, LMODE, NCSTART_AIREP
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
!   config - Configure VarBC for AIREP data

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

INTEGER(KIND=JPIM) :: IS
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:CONFIG',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') myname//': Configuring AIREP VarBC'

DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%NPARAM       = 3  
  YCONFIG(IS)%NPREDCS(:)   = NPREDCS_AIREP ! p0
  YCONFIG(IS)%ZPARAMS(:)   = 0.0_JPRB      ! a priori parameter estimates
  YCONFIG(IS)%LLCONST(:)   = .FALSE.       ! keep this parameter fixed
  YCONFIG(IS)%QCPARMS      = (/999.0_JPRB,30.0_JPRB/)  ! quality control parameters
  YCONFIG(IS)%NBGSTDV      = 0             ! background constraint
  YCONFIG(IS)%LLMODE       = .FALSE.       ! correct mode of pdf, rather than mean
ENDDO

YCONFIG(1)%NAME    = 'AIRCT'
YCONFIG(1)%NSENSOR = 141
YCONFIG(1)%DFGDEP  = 20.0_JPRB

YCONFIG(2)%NAME    = 'CODAR'
YCONFIG(2)%NSENSOR =  41
YCONFIG(2)%DFGDEP  = 20.0_JPRB

YCONFIG(3)%NAME    = 'COLBA'
YCONFIG(3)%NSENSOR = 241
YCONFIG(3)%DFGDEP  = 20.0_JPRB

YCONFIG(4)%NAME    = 'AMDAR'
YCONFIG(4)%NSENSOR = 144           ! Also 146 (WIGOS-AMDAR) hardwired below
YCONFIG(4)%DFGDEP  = 20.0_JPRB

YCONFIG(5)%NAME    = 'ACARS'
YCONFIG(5)%NSENSOR = 145           ! Also 149 (ACARSmr) hardwired below
YCONFIG(5)%DFGDEP  = 20.0_JPRB

YCONFIG(6)%NAME    = 'TAMDR'
YCONFIG(6)%NSENSOR = 148
YCONFIG(6)%DFGDEP  = 20.0_JPRB


! Switches by sensor:
! ------------------
LBC_AIRCT = .TRUE. 
LBC_CODAR = .TRUE. 
LBC_COLBA = .TRUE. 
LBC_AMDAR = .TRUE. 
LBC_ACARS = .TRUE. 
LBC_TAMDR = .TRUE. 

! Background error parameters by sensor:
! -------------------------------------
NBG_AIRCT = 100
NBG_CODAR = 100
NBG_COLBA = 100
NBG_AMDAR = 100
NBG_ACARS = 100
NBG_TAMDR = 100

! Panic button:
! ------------
LBC_AIREP = .FALSE. ! If this is false then no AIREP bias correction

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_AIREP = .FALSE. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
LCONST = .FALSE.

! Correct mode rather than mean:
! -----------------------------
LMODE = .FALSE.

! Cold start option:
! ------------------
NCSTART_AIREP = CSTART_ZERO

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_AIREP, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_AIREP')
READ(NULNAM,NAMVARBC_AIREP)
      
IF (.NOT. (LBC_AIREP .AND. LBC_AIRCT)) YCONFIG( 1)%NPARAM = 0    
IF (.NOT. (LBC_AIREP .AND. LBC_CODAR)) YCONFIG( 2)%NPARAM = 0    
IF (.NOT. (LBC_AIREP .AND. LBC_COLBA)) YCONFIG( 3)%NPARAM = 0    
IF (.NOT. (LBC_AIREP .AND. LBC_AMDAR)) YCONFIG( 4)%NPARAM = 0    
IF (.NOT. (LBC_AIREP .AND. LBC_ACARS)) YCONFIG( 5)%NPARAM = 0    
IF (.NOT. (LBC_AIREP .AND. LBC_TAMDR)) YCONFIG( 6)%NPARAM = 0    

YCONFIG(1)%NBGSTDV = NBG_AIRCT    
YCONFIG(2)%NBGSTDV = NBG_CODAR    
YCONFIG(3)%NBGSTDV = NBG_COLBA    
YCONFIG(4)%NBGSTDV = NBG_AMDAR    
YCONFIG(5)%NBGSTDV = NBG_ACARS    
YCONFIG(6)%NBGSTDV = NBG_TAMDR    

DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%LLCONST(:) = LCONST
  YCONFIG(IS)%LLMODE     = LMODE
  YCONFIG(IS)%NCSTART    = NCSTART_AIREP
ENDDO

! Override settings for individual layers/predictors:
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_AIREP, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_AIREP')
READ(NULNAM,NAMVARBC_AIREP)

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE CONFIG
!-----------------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY (CDKEY, CDSTATID, KSENSOR)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of AIREP data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY
CHARACTER(LEN=*)  , INTENT(IN)  :: CDSTATID
INTEGER(KIND=JPIM), INTENT(IN)  :: KSENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

!WRITE(cdkey,'(a,x,i0)') cdstatid, ksensor
WRITE(CDKEY,'(a8,x,i10)') CDSTATID, KSENSOR

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE DECODE_GROUPKEY (CDKEY, CDSTATID, KSENSOR)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of AIREP data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
CHARACTER(LEN=*)  , INTENT(OUT) :: CDSTATID
INTEGER(KIND=JPIM), INTENT(OUT) :: KSENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

!READ(cdkey,*) cdstatid, ksensor
READ(CDKEY,'(a8,x,i10)') CDSTATID, KSENSOR

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:DECODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE DECODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of AIREP data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

CHARACTER(LEN=LEN_STATID)   :: CLSTATID
CHARACTER(LEN=80)           :: CLDESC
INTEGER(KIND=JPIM) :: ISENSOR, J, ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GROUPDESCR',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, CLSTATID, ISENSOR)

CLDESC(:) = ' '
WRITE(CLDESC,'(a,4x,3a,i0)') 'AIREP', &
          & ' statid=', CLSTATID, ' sensor=', ISENSOR

ILEN = LEN(CLDESC)
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GROUPDESCR',1,ZHOOK_HANDLE)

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

CHARACTER(LEN=LEN_STATID)   :: CLSTATID
INTEGER(KIND=JPIM) :: ISENSOR
INTEGER(KIND=JPIM) :: IS, JS, INS
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_groups)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:FIND_GROUPS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') myname//': Looking for AIREP data groups..'

! Find all satellite/sensor combinations for this codetype 
! --------------------------------------------------------
CALL FIND_SENSORS (INS)

! Return group descriptions for VarBC
! -----------------------------------
KNG = 0
IF (LBC_AIREP .AND. INS>0) THEN

  DO IS = 1, INS  ! Look at each sensor

    CLSTATID = YSENSORS(IS)%CCSTATID
    ISENSOR  = YSENSORS(IS)%NSENSOR

    DO JS = 1, SIZE(YCONFIG)
      IF (YCONFIG(JS)%NSENSOR==ISENSOR .AND. YCONFIG(JS)%NPARAM>0) THEN 
        KNG = KNG + 1
        IF (KNG>SIZE(CDKEYS)) CALL ABOR1(MYNAME//': Insufficient allocation.')
        CALL ENCODE_GROUPKEY (CDKEYS(KNG), CLSTATID, ISENSOR)
      ENDIF
    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') myname//': ', kng, ' AIREP data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:FIND_GROUPS',1,ZHOOK_HANDLE)

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE FIND_SENSORS (KNS)

INTEGER(KIND=JPIM), INTENT(OUT) :: KNS

INTEGER(KIND=JPIM)  :: IS, ISENSOR, ICODETYPE
INTEGER(KIND=JPIM)  :: IRET, INFO(1), IC, J
REAL(KIND=JPRB)     :: ZINFO(0)
REAL(KIND=JPRB)     :: ZHOOK_HANDLE
CHARACTER (LEN=LEN_STATID) :: CLSTATID

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:FIND_SENSORS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') &
 &   myname//': Checking ODB for available statid/sensor combinations'

 CALL GETDB('GETAIREPID', 0, IRET, INFO, 0, ZINFO, 0, &
           & -1, -1, -1, -1, -1, -1)  

IC = 0
DO IS = 1, SIZE(YCONFIG) ! For each sensor, ..
  ISENSOR  = YCONFIG(IS)%NSENSOR
  CLSTATID = '        '
  DO J = 1, NROWS_ROBSU ! .. find all distinct statid's
    ICODETYPE = ROBSU(J,MDB_CODETYPE_AT_HDR)
    IF (ICODETYPE == 146) ICODETYPE = 144  ! treat WIGOS-AMDAR as AMDAR
    IF (ICODETYPE == 149) ICODETYPE = 145  ! treat ACARSmr as ACARS

    IF (ICODETYPE /= ISENSOR) CYCLE
    IC = IC + 1
    CLSTATID  = TRANSFER(ROBSU(J,MDBSID), CLSTATID)
    IF (IC>JPMXNS) THEN
      WRITE(NULOUT,'(" Insufficient allocation - increase jpmxns: ",i10)') jpmxns
      CALL FLUSH(NULOUT)
      CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxns')
    ENDIF
    YSENSORS(IC)%CCSTATID = CLSTATID
    YSENSORS(IC)%NSENSOR = ISENSOR
  ENDDO
ENDDO
KNS = IC

CALL PUTDB('GETAIREPID', 0, IRET, INFO, 0, ZINFO, 0)

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:FIND_SENSORS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE FIND_SENSORS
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
CHARACTER(LEN=LEN_STATID)   :: CLSTATID
LOGICAL            :: LLMATCH
INTEGER(KIND=JPIM) :: ISENSOR, JS

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GET_PREDICTORS',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, CLSTATID, ISENSOR)

LLMATCH = .FALSE.
DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NSENSOR==ISENSOR) THEN
    KNPARAM            = YCONFIG(JS)%NPARAM
    KPREDCS(1:KNPARAM) = YCONFIG(JS)%NPREDCS(1:KNPARAM)
    PPARAMS(1:KNPARAM) = YCONFIG(JS)%ZPARAMS(1:KNPARAM) 
    KCSTART            = YCONFIG(JS)%NCSTART
    LDRESET            = YCONFIG(JS)%LRESET
    PDFGDEP            = YCONFIG(JS)%DFGDEP
    PQCPARMS(1:JPMXNQC)= YCONFIG(JS)%QCPARMS(1:JPMXNQC)
    LLMATCH = .TRUE.
    EXIT   
  ENDIF
ENDDO

IF (.NOT. LLMATCH) CALL ABOR1(MYNAME//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GET_PREDICTORS',1,ZHOOK_HANDLE)

END SUBROUTINE GET_PREDICTORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, KBGSTDV, PDFGDEP )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of AIREP data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KNPARAM
INTEGER(KIND=JPIM), INTENT(OUT) :: KBGSTDV
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP

INTEGER(KIND=JPIM) :: JS, ISENSOR
CHARACTER(LEN=LEN_STATID) :: CLSTATID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
LOGICAL            :: LLMATCH

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GET_MIN',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, CLSTATID, ISENSOR)

LLMATCH = .FALSE.    
DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NSENSOR==ISENSOR) THEN
    KBGSTDV = YCONFIG(JS)%NBGSTDV
    PDFGDEP = YCONFIG(JS)%DFGDEP
    LLMATCH = .TRUE.
    EXIT
  ENDIF
ENDDO

IF (.NOT. LLMATCH) CALL ABOR1(MYNAME//': No match.')

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:GET_MIN',1,ZHOOK_HANDLE)

END SUBROUTINE GET_MIN
!-----------------------------------------------------------------------------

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

INTEGER(KIND=JPIM), INTENT(IN) :: KNG
INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG)
CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS
INTEGER(KIND=JPIM) :: ICODETYPE, ISENSOR
REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE
CHARACTER (LEN=LEN_STATID) :: CLSTATID, CLSTID
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:SET_VARBCIX',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_AIREP',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET

DO JG = 1, KNG

  CALL DECODE_GROUPKEY (CDKEYS(JG), CLSTATID, ISENSOR)

  DO JOBS = 1, ILEN

    CLSTID    = TRANSFER(ROBHDR(JOBS,MDBSID), CLSTID)
    ICODETYPE = ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
    IF (ICODETYPE == 146) ICODETYPE = 144  ! treat WIGOS-AMDAR as AMDAR
    IF (ICODETYPE == 149) ICODETYPE = 145  ! treat ACARSmr as ACARS

    IF (CLSTID == CLSTATID .AND. ICODETYPE == ISENSOR) THEN 

      ROBHDR(JOBS,MDB_VARBC_IX_AT_BODY) = KIX(JG)

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_AIREP',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VARBC_AIREP:SET_VARBCIX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_AIREP
