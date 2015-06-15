MODULE VARBC_TCWV
!-----------------------------------------------------------------------
!   VARBC_TCWV - Module for variational bias correction (total column water vapour)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (TCWV data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   Anne Fouilloux 31/03/2010 Add a new codetype for meris (ntcwc)
!   Paul Poli      03/03/2011 Specify quality control parameters, TCWV-only coldstart
!------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMLUN    , ONLY : NULOUT, NULNAM
USE YOMCOCTP  , ONLY : NSATEM, NTCWC
USE YOMCOSJO  , ONLY : JOT
USE YOMSATS   , ONLY : SATGRP_TABLE, NSATGRP 
USE VARBC_PRED, ONLY : NPREDCS_RAD, NQCPARMS
USE VARBC_TABLE,ONLY : CSTART_ZERO
USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_TCWV, LCOLDSTART_TCWV
PUBLIC VARBC_TCWV_CONFIG, VARBC_TCWV_GROUPS
PUBLIC VARBC_TCWV_VARBCIX, VARBC_TCWV_PRED
PUBLIC VARBC_TCWV_MIN, VARBC_TCWV_GROUPDESCR

INTERFACE VARBC_TCWV_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_TCWV_CONFIG

INTERFACE VARBC_TCWV_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_TCWV_GROUPS

INTERFACE VARBC_TCWV_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_TCWV_GROUPDESCR

INTERFACE VARBC_TCWV_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_TCWV_PRED

INTERFACE VARBC_TCWV_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_TCWV_VARBCIX

INTERFACE VARBC_TCWV_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_TCWV_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_TCWV'

! Table for available satellite/sensor combinations 
! -------------------------------------------------
TYPE TYPE_SENSORS
  INTEGER(KIND=JPIM) :: NBUFRID 
  INTEGER(KIND=JPIM) :: NSENSOR 
END TYPE TYPE_SENSORS

INTEGER(KIND=JPIM), PARAMETER :: JPMXNS = 100   ! max number of sat/sensor combinations
TYPE(TYPE_SENSORS) :: YSENSORS(1:JPMXNS)

INTEGER(KIND=JPIM), PARAMETER :: JPMXNP = SIZE(NPREDCS_RAD) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: JPMXNQC = NQCPARMS ! max number of quality control parameters

! Table for settings by instrument
! --------------------------------
TYPE TYPE_CONFIG
  CHARACTER(LEN=20)  :: NAME              ! instrument name
  INTEGER(KIND=JPIM) :: NSENSOR           ! sensor id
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
TYPE(TYPE_CONFIG)  :: YCONFIG(1)
LOGICAL            :: LBC_TCWV, LCOLDSTART_TCWV
LOGICAL            :: LBC_MERIS
INTEGER(KIND=JPIM) :: NBG_MERIS
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LMODE              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: NCSTART_TCWV       ! Global cold start configuration

NAMELIST /NAMVARBC_TCWV/ YCONFIG, &
                      & LBC_TCWV, &
                      & LCOLDSTART_TCWV, &
                      & LBC_MERIS, &
                      & NBG_MERIS, &
                      & LCONST, LMODE, NCSTART_TCWV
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
!   config - Configure VarBC for TCWV data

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

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:CONFIG',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') myname//': Configuring TCWV VarBC'

DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%NPARAM       = 1  
  YCONFIG(IS)%NPREDCS(:)   = 0            ! p0
  YCONFIG(IS)%ZPARAMS(:)   = 0.0_JPRB     ! a priori parameter estimates
  YCONFIG(IS)%LLCONST(:)   = .FALSE.      ! keep this parameter fixed
  YCONFIG(IS)%QCPARMS      = (/999.0_JPRB,30.0_JPRB/) ! quality control parameters
  YCONFIG(IS)%NBGSTDV      = 0            ! background constraint
  YCONFIG(IS)%LLMODE       = .FALSE.      ! correct mode of pdf, rather than mean
ENDDO

YCONFIG(1)%NAME    = 'MERIS'
YCONFIG(1)%NSENSOR = 174
YCONFIG(1)%DFGDEP  = 20.0_JPRB
YCONFIG(1)%NPARAM  = 2
YCONFIG(1)%NPREDCS(1:2) = (/0,4/)

! Switches by sensor:
! ------------------
LBC_MERIS = .TRUE. 

! Background error parameters by sensor:
! -------------------------------------
NBG_MERIS = 5000 

! Panic button:
! ------------
LBC_TCWV = .TRUE. ! If this is false then no TCWV bias correction

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_TCWV = .FALSE. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
LCONST = .FALSE.

! Correct mode rather than mean:
! -----------------------------
LMODE = .FALSE.

! Cold start option:
! ------------------
NCSTART_TCWV = CSTART_ZERO

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TCWV, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_TCWV')
READ(NULNAM,NAMVARBC_TCWV)
      
IF (.NOT. (LBC_TCWV .AND. LBC_MERIS)) YCONFIG( 1)%NPARAM = 0    

YCONFIG(1)%NBGSTDV = NBG_MERIS    

DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%LLCONST(:) = LCONST
  YCONFIG(IS)%LLMODE     = LMODE
  YCONFIG(IS)%NCSTART    = NCSTART_TCWV
ENDDO

! Override settings for individual layers/predictors:
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TCWV, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_TCWV')
READ(NULNAM,NAMVARBC_TCWV)

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE CONFIG
!-----------------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY (CDKEY, KBUFRID, KSENSOR)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of TCWV data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KBUFRID, KSENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

WRITE(CDKEY,'(2(i0,x))') KBUFRID, KSENSOR

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE DECODE_GROUPKEY (CDKEY, KBUFRID, KSENSOR)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of TCWV data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KBUFRID, KSENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

READ(CDKEY,*) KBUFRID, KSENSOR

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:DECODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE DECODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of TCWV data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

CHARACTER(LEN=80)  :: CLDESC
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, J, ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GROUPDESCR',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR)

! Fallback string

CLDESC(:) = ' '
WRITE(CLDESC,'(a,4x,2(a,i0),a,f0.2)') 'TCWV', &
          & ' satid=', IBUFRID, ' sensor=', ISENSOR

! Try to get string from SATGRP_TABLE

DO J = 1, NSATGRP
  IF (SATGRP_TABLE(J)%CODETYPE/=NTCWC  ) CYCLE  
  IF (SATGRP_TABLE(J)%BUFRID  /=IBUFRID) CYCLE  
  IF (SATGRP_TABLE(J)%SENSOR  /=ISENSOR) CYCLE 
  WRITE(CLDESC,'(a,4x,a,4x,a,f0.2)') 'TCWV', &
          & TRIM(JOT(NSATEM)%JOST(J)%SNAME)
ENDDO

ILEN = LEN(CLDESC)
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GROUPDESCR',1,ZHOOK_HANDLE)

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

INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR
INTEGER(KIND=JPIM) :: IS, JS, INS
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_groups)'

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:FIND_GROUPS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') myname//': Looking for TCWV data groups..'

! Find all satellite/sensor combinations for this codetype 
! --------------------------------------------------------
CALL FIND_SENSORS (INS)

! Return group descriptions for VarBC
! -----------------------------------
KNG = 0
IF (LBC_TCWV .AND. INS>0) THEN

  DO IS = 1, INS  ! Look at each sensor

    IBUFRID = YSENSORS(IS)%NBUFRID
    ISENSOR = YSENSORS(IS)%NSENSOR

    DO JS = 1, SIZE(YCONFIG)
      IF (YCONFIG(JS)%NSENSOR==ISENSOR .AND. YCONFIG(JS)%NPARAM>0) THEN 
        KNG = KNG + 1
        IF (KNG>SIZE(CDKEYS)) CALL ABOR1(MYNAME//': Insufficient allocation.')
        CALL ENCODE_GROUPKEY (CDKEYS(KNG), IBUFRID, ISENSOR)
      ENDIF
    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') myname//': ', kng, ' TCWV data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:FIND_GROUPS',1,ZHOOK_HANDLE)

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE FIND_SENSORS (KNS)

INTEGER(KIND=JPIM), INTENT(OUT) :: KNS

INTEGER(KIND=JPIM) :: IBUFRID, IS, ISENSOR
INTEGER(KIND=JPIM) :: IRET, INFO(1), IC, J
REAL(KIND=JPRB)    :: ZINFO(0)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:FIND_SENSORS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') &
 &   myname//': Checking ODB for available bufrid/sensor combinations'

CALL GETDB('GETSATID', 0, IRET, INFO, 0, ZINFO, 0, &
          & -1, -1, -1, -1, -1, -1)  

! ROBSU(:,MDB_SATID_AT_SAT   ) contains bufrid
! ROBSU(:,MDBSSIA            ) contains sensor
! ROBSU(:,MDB_CODETYPE_AT_HDR) contains codetype

IC = 0
DO IS = 1, SIZE(YCONFIG) ! For each sensor, ..
  ISENSOR = YCONFIG(IS)%NSENSOR
  IBUFRID = -1
  DO J = 1, NROWS_ROBSU ! .. find all distinct bufrid's
    IF (ROBSU(J,MDBSSIA            )/=ISENSOR) CYCLE
    IF (ROBSU(J,MDB_CODETYPE_AT_HDR)/=NTCWC  ) CYCLE
    IF (ROBSU(J,MDB_SATID_AT_SAT)   ==IBUFRID) CYCLE ! duplicate
    IBUFRID = ROBSU(J,MDB_SATID_AT_SAT)
    IC = IC + 1
    IF (IC>JPMXNS) &
      & CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxnsAT')
    YSENSORS(IC)%NBUFRID = IBUFRID
    YSENSORS(IC)%NSENSOR = ISENSOR
    WRITE(NULOUT,'(2(a,i0))') myname//': bufrid=', ibufrid, ' sensor=', isensor
  ENDDO
ENDDO
KNS = IC

CALL PUTDB('GETSATID', 0, IRET, INFO, 0, ZINFO, 0)

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:FIND_SENSORS',1,ZHOOK_HANDLE)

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

LOGICAL            :: LLMATCH
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR, JS
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GET_PREDICTORS',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR)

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

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GET_PREDICTORS',1,ZHOOK_HANDLE)

END SUBROUTINE GET_PREDICTORS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, KBGSTDV, PDFGDEP )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of TCWV data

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

INTEGER(KIND=JPIM) :: JS, IBUFRID, ISENSOR
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
LOGICAL            :: LLMATCH

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GET_MIN',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, ISENSOR)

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

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:GET_MIN',1,ZHOOK_HANDLE)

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

INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS, IBODY
INTEGER(KIND=JPIM) :: IBUFRID, ISENSOR
REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:SET_VARBCIX',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_TCWV',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET
DO JG = 1, KNG

  CALL DECODE_GROUPKEY (CDKEYS(JG), IBUFRID, ISENSOR)

  DO JOBS = 1, ILEN

    IF (ROBHDR(JOBS,MDB_SATID_AT_SAT) == IBUFRID .AND. &
      & ROBHDR(JOBS,MDBSSIA         ) == ISENSOR       ) THEN 

      IBODY = MLNKH2B(JOBS+1) - 1
      ROBODY(IBODY,MDB_VARBC_IX_AT_BODY) = KIX(JG)

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_TCWV',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VARBC_TCWV:SET_VARBCIX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_TCWV
