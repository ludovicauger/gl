MODULE VARBC_GBRAD
!-----------------------------------------------------------------------------------------
!   VARBC_GBRAD - Module for variational bias correction (ground-based radar data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (ground-based radar data)

!   Authors.
!   --------
!   Dick Dee (ECMWF)

!   Original    2008/10/01

!   Modifications.
!   --------------
!   Philippe Lopez  ECMWF  2010/09/17  Version for ground-based radar precipitation data.
!   Paul Poli       ECMWF  2011/03/03  Specify quality control parameters, GBRAD-only coldstart
!-----------------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMLUN  , ONLY : NULOUT, NULNAM
USE YOMANCS , ONLY : RMDI 
USE VARBC_PRED, ONLY: NPREDCS_GBRAD, NQCPARMS
USE VARBC_TABLE, ONLY: CSTART_ZERO

USE YOMDB

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC LBC_GBRAD, LCOLDSTART_GBRAD
PUBLIC VARBC_GBRAD_CONFIG, VARBC_GBRAD_GROUPS
PUBLIC VARBC_GBRAD_VARBCIX, VARBC_GBRAD_PRED
PUBLIC VARBC_GBRAD_MIN, VARBC_GBRAD_GROUPDESCR
PUBLIC LBC_NEXRAD, LBC_OPERA

INTERFACE VARBC_GBRAD_CONFIG
  MODULE PROCEDURE CONFIG
END INTERFACE VARBC_GBRAD_CONFIG

INTERFACE VARBC_GBRAD_GROUPS
  MODULE PROCEDURE FIND_GROUPS
END INTERFACE VARBC_GBRAD_GROUPS

INTERFACE VARBC_GBRAD_GROUPDESCR
  MODULE PROCEDURE GROUPDESCR
END INTERFACE VARBC_GBRAD_GROUPDESCR

INTERFACE VARBC_GBRAD_PRED
  MODULE PROCEDURE GET_PREDICTORS
END INTERFACE VARBC_GBRAD_PRED

INTERFACE VARBC_GBRAD_VARBCIX
  MODULE PROCEDURE SET_VARBCIX
END INTERFACE VARBC_GBRAD_VARBCIX

INTERFACE VARBC_GBRAD_MIN
  MODULE PROCEDURE GET_MIN
END INTERFACE VARBC_GBRAD_MIN

CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_GBRAD'

INTEGER(KIND=JPIM), PARAMETER :: JPMXNP = SIZE(NPREDCS_GBRAD) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: JPMXNQC = NQCPARMS ! max number of quality control parameters

! Table for settings by sensor/channel
! ------------------------------------
TYPE TYPE_CONFIG
  CHARACTER(LEN=20)  :: NAME              ! name of radar rain composite
  INTEGER(KIND=JPIM) :: NPARAM            ! number of parameters
  INTEGER(KIND=JPIM) :: NPREDCS(JPMXNP)   ! list of predictors
  LOGICAL            :: LLCONST(JPMXNP)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: ZPARAMS(JPMXNP)   ! a priori parameter values
  REAL(KIND=JPRB)    :: DFGDEP            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: QCPARMS(JPMXNQC)  ! quality control parameters
  INTEGER(KIND=JPIM) :: NCSTART           ! cold start option
  INTEGER(KIND=JPIM) :: NBGSTDV           ! eqv #obs for background constraint
  INTEGER(KIND=JPIM) :: NBUFRID           ! bufr type of given radar composite
  CHARACTER(LEN=8)   :: COMPOID           ! radar composite name
  LOGICAL            :: LRESET            ! flag to reset parameters
  LOGICAL            :: LLMODE            ! flag for mode correction
END TYPE TYPE_CONFIG

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(TYPE_CONFIG)  :: YCONFIG(2)
LOGICAL            :: LBC_GBRAD, LCOLDSTART_GBRAD
LOGICAL            :: LBC_NEXRAD, LBC_OPERA
INTEGER(KIND=JPIM) :: NBG_NEXRAD, NBG_OPERA
INTEGER(KIND=JPIM) :: NBG_NEXRAD_MIN, NBG_OPERA_MIN  ! Minimum eqv #obs for background constraint
LOGICAL            :: LCONST             ! Keep all VarBC parameters fixed
LOGICAL            :: LMODE              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: NHRESOL            ! resolution of 4D-Var trajectories
INTEGER(KIND=JPIM) :: NCSTART_GBRAD     ! Global cold start configuration

NAMELIST /NAMVARBC_GBRAD/ YCONFIG, &
                      & LBC_GBRAD, &
                      & LCOLDSTART_GBRAD, &
                      & LBC_NEXRAD, LBC_OPERA, &
                      & NBG_NEXRAD, NBG_OPERA, &
                      & NBG_NEXRAD_MIN, NBG_OPERA_MIN, &
                      & LCONST, LMODE, NHRESOL ,&
                      & NCSTART_GBRAD 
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
!   config - Configure ground-based radar VarBC

!   Interface.
!   ----------
!   CALL config

!   Authors.
!   --------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!--------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IS, IC
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (config)'

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:config',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') MYNAME//': Configuring ground-based radar VarBC'

! default settings:
! ----------------
DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%NAME       = ' '  
  YCONFIG(IS)%NBUFRID    = -1
  YCONFIG(IS)%COMPOID    = ' '
  YCONFIG(IS)%NPARAM     = 0  
  YCONFIG(IS)%NPREDCS(:) = 0
  YCONFIG(IS)%ZPARAMS(:) = RMDI
  YCONFIG(IS)%LLCONST(:) = .FALSE.
  YCONFIG(IS)%DFGDEP     = 5.0_JPRB
  YCONFIG(IS)%QCPARMS    = (/999.0_JPRB,30.0_JPRB/)  ! quality control parameters
  YCONFIG(IS)%NBGSTDV    = 0
  YCONFIG(IS)%LLMODE     = .FALSE. 
ENDDO

! Default resolution used in 4D-Var trajectories (to be overwritten from namelist)
NHRESOL=1279
 
IC = 0
IC = IC + 1
YCONFIG(IC)%NAME = 'NCEP Stage IV'
YCONFIG(IC)%COMPOID = 'STAGE IV'
YCONFIG(IC)%NBUFRID = 125
YCONFIG(IC)%NPARAM = 6
YCONFIG(IC)%NPREDCS(1:6) = (/19,20,21,22,23,24/)
! A-priori values of VarBC coefficients
!yconfig(ic)%zparams(1:6) = (/-0.01,0.0,0.0,0.02,0.025,0.03/)

IC = IC + 1
YCONFIG(IC)%NAME = 'OPERA/Odyssey'
YCONFIG(IC)%COMPOID = 'OPERA'
YCONFIG(IC)%NBUFRID = 125
YCONFIG(IC)%NPARAM = 6
YCONFIG(IC)%NPREDCS(1:6) = (/19,20,21,22,23,24/)

! Switches by radar type:
! -----------------------
LBC_NEXRAD = .TRUE.
LBC_OPERA = .TRUE.

! Panic button:
! ------------
LBC_GBRAD = .TRUE. ! If this is false then no bias correction

! Background error parameters by radar type.
! Reference value for T1279 resolution:
! -----------------------------------------
NBG_NEXRAD=20000
NBG_OPERA=20000

! Minimum eq #obs
! ---------------
NBG_NEXRAD_MIN=100
NBG_OPERA_MIN=100

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
LCOLDSTART_GBRAD = .FALSE. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
LCONST = .FALSE.

! Correct mode rather than mean:
! -----------------------------
LMODE = .FALSE.

! Cold start option:
! ------------------
NCSTART_GBRAD = CSTART_ZERO

WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_GBRAD, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC_GBRAD')
READ(NULNAM,NAMVARBC_GBRAD)

IC = 0
IC = IC + 1
IF (.NOT. (LBC_GBRAD .AND. LBC_NEXRAD)) YCONFIG(IC)%NPARAM = 0       
IC = IC + 1
IF (.NOT. (LBC_GBRAD .AND. LBC_OPERA)) YCONFIG(IC)%NPARAM = 0       

! Background error parameters by radar type.
! Dependent on 4D-Var trajectory resolution
! with minimum value set to nbg_XXX_min.
! ------------------------------------------
IC = 0
IC = IC + 1
YCONFIG(IC)%NBGSTDV = MAX(NINT(REAL(NBG_NEXRAD,JPRB)*(REAL(NHRESOL,JPRB)/REAL(1279,JPRB))**2), &
                   &      NBG_NEXRAD_MIN)
IC = IC + 1
YCONFIG(IC)%NBGSTDV = MAX(NINT(REAL(NBG_OPERA,JPRB)*(REAL(NHRESOL,JPRB)/REAL(1279,JPRB))**2), &
                   &      NBG_OPERA_MIN)

DO IS = 1, SIZE(YCONFIG,1)
  YCONFIG(IS)%LLCONST(:) = LCONST  
  YCONFIG(IS)%LLMODE     = LMODE  
  YCONFIG(IS)%NCSTART    = NCSTART_GBRAD 
ENDDO

! Override settings for individual radar types/predictors:
! --------------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC_GBRAD, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC_GBRAD')
READ(NULNAM,NAMVARBC_GBRAD)

IC = 0
IC = IC + 1
IF (LBC_GBRAD .AND. LBC_NEXRAD) THEN
  WRITE(NULOUT,'(a,1x,i8)') MYNAME//': nbgstdv for NEXRAD data :',YCONFIG(IC)%NBGSTDV 
ENDIF
IC = IC + 1
IF (LBC_GBRAD .AND. LBC_OPERA) THEN
  WRITE(NULOUT,'(a,1x,i8)') MYNAME//': nbgstdv for OPERA data :',YCONFIG(IC)%NBGSTDV 
ENDIF
   
IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:config',1,ZHOOK_HANDLE)

END SUBROUTINE CONFIG
!-----------------------------------------------------------------------

SUBROUTINE ENCODE_GROUPKEY (CDKEY, KBUFRID, CDCOMPOID)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of radar composite data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KBUFRID
CHARACTER(LEN=8)  , INTENT(IN)  :: CDCOMPOID

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_GBRAD:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

WRITE(CDKEY,'(i10,1x,a8)') KBUFRID, CDCOMPOID

IF (LHOOK) CALL DR_HOOK('VARBC_GBRAD:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE ENCODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE DECODE_GROUPKEY (CDKEY, KBUFRID, CDCOMPOID)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of radar composite data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(OUT) :: KBUFRID
CHARACTER(LEN=8)  , INTENT(OUT) :: CDCOMPOID

REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_GBRAD:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

READ(CDKEY,'(i10,1x,a8)') KBUFRID, CDCOMPOID

IF (LHOOK) CALL DR_HOOK('VARBC_GBRAD:DECODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE DECODE_GROUPKEY
!-----------------------------------------------------------------------

SUBROUTINE GROUPDESCR (CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of radiance data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(IN)  :: CDKEY
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR

CHARACTER(LEN=80)  :: CLDESC
CHARACTER(LEN=8)   :: CLCOMPOID
INTEGER(KIND=JPIM) :: IBUFRID, J, ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:groupdescr',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, CLCOMPOID)

! Fallback string

WRITE(CLDESC,'(a,4x,a,i0,a,1x,a8)') 'ground-based radar composites', &
          & ' bufrid=', IBUFRID,' compoid=', CLCOMPOID

ILEN = LEN(CLDESC)
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase string length')

CDESCR(1:ILEN) = CLDESC

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:groupdescr',1,ZHOOK_HANDLE)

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
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: CDKEYS(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KNG

INTEGER(KIND=JPIM) :: IRET, INFO(1), IC, IS, JS, J
INTEGER(KIND=JPIM) :: IBUFRID
INTEGER(KIND=JPIM) :: I_YBUFRID(SIZE(YCONFIG))
CHARACTER(LEN=1)   :: COUT(8) 
CHARACTER(LEN=8)   :: CLCOMPOID, CLCOMPOID_ODB
CHARACTER(LEN=8)   :: CL_YCOMPOID(SIZE(YCONFIG))
REAL(KIND=JPRB)    :: ZINFO(0)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (find_groups)'

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:find_groups',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') MYNAME//': Looking for ground-based radar data groups (composites)..'

! Find all radar composites in the present data 
! ---------------------------------------------

CALL GETDB('GETGBRADID', 0, IRET, INFO, 0, ZINFO, 0, &
          & -1, -1, -1, -1, -1, -1)  

! ROBSU(:,MDB_SUBTYPE_AT_HDR) contains bufrid
! ROBSU(:,MDB_SOURCE_AT_HDR) contains radar composite name

IC = 0
DO IS = 1, SIZE(YCONFIG)  ! For each type of radar composite, ..
  IBUFRID = YCONFIG(IS)%NBUFRID
  CLCOMPOID = YCONFIG(IS)%COMPOID
  DO J = 1, NROWS_ROBSU ! .. find all distinct bufrid's
!   ODB source info needs to be converted from type real to character string.
    COUT = TRANSFER(ROBSU(J,MDB_SOURCE_AT_HDR),COUT)
    WRITE(CLCOMPOID_ODB,'(8a1)') COUT
    IF (ROBSU(J,MDB_SUBTYPE_AT_HDR) /= IBUFRID .OR. CLCOMPOID_ODB /= CLCOMPOID) CYCLE 
    IC = IC + 1
    WRITE(NULOUT,'(a,i4,a,a8)') MYNAME//': bufrid=', IBUFRID,' radar composite=', CLCOMPOID
    I_YBUFRID(IC)=IBUFRID
    CL_YCOMPOID(IC)=CLCOMPOID
    EXIT
  ENDDO
ENDDO

CALL PUTDB('GETGBRADID', 0, IRET, INFO, 0, ZINFO, 0)

! Return group descriptions for VarBC
! -----------------------------------
KNG=0
IF (LBC_GBRAD .AND. IC > 0) THEN
  DO IS = 1, IC  ! Look at each radar composite
    IBUFRID = I_YBUFRID(IS)
    CLCOMPOID = CL_YCOMPOID(IS)
    DO JS = 1, SIZE(YCONFIG)     
      IF (YCONFIG(JS)%NBUFRID == IBUFRID .AND. YCONFIG(JS)%COMPOID == CLCOMPOID .AND. &
        & YCONFIG(JS)%NPARAM > 0) THEN
!       This group requires bias correction; add it to the list of keys
        KNG = KNG + 1
        IF (KNG > SIZE(CDKEYS)) CALL ABOR1(MYNAME//': Insufficient allocation.')
        CALL ENCODE_GROUPKEY (CDKEYS(KNG), IBUFRID, CLCOMPOID)
      ENDIF
    ENDDO
  ENDDO
  WRITE(NULOUT,'(a,i3,a)') MYNAME//': ', KNG, ' radar composite(s) for VarBC'
ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:find_groups',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE FIND_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE GET_MIN ( CDKEY, KNPARAM, &
                   & LDCONST, KBGSTDV, LDMODE, PDFGDEP )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of radar data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: CDKEY
INTEGER(KIND=JPIM), INTENT(IN)  :: KNPARAM
INTEGER(KIND=JPIM), INTENT(OUT) :: KBGSTDV
LOGICAL           , INTENT(OUT) :: LDCONST(KNPARAM), LDMODE
REAL(KIND=JPRB)   , INTENT(OUT) :: PDFGDEP

INTEGER(KIND=JPIM) :: JS, IBUFRID
LOGICAL            :: LLMATCH
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=8)   :: CLCOMPOID

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:get_min',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, CLCOMPOID)

DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NBUFRID == IBUFRID .AND. YCONFIG(JS)%COMPOID == CLCOMPOID) THEN
    IF (KNPARAM /= YCONFIG(JS)%NPARAM) THEN
      WRITE(NULOUT,'(a)'   ) MYNAME//': Parameter mismatch!'
      WRITE(NULOUT,'(2a)'  ) ' groupkey=', CDKEY
      WRITE(NULOUT,'(a,i0)') ' nparam=', KNPARAM
      WRITE(NULOUT,'(a,i0)') ' yconfig(js)%nparam=', YCONFIG(JS)%NPARAM  
      CALL ABOR1(MYNAME//': Number of parameters does not match.')
    ENDIF
  ENDIF
ENDDO

LLMATCH = .FALSE.    
DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NBUFRID == IBUFRID .AND. YCONFIG(JS)%COMPOID == CLCOMPOID) THEN
    LDCONST(:) = YCONFIG(JS)%LLCONST(1:KNPARAM)
    KBGSTDV    = YCONFIG(JS)%NBGSTDV
    LDMODE     = YCONFIG(JS)%LLMODE
    PDFGDEP    = YCONFIG(JS)%DFGDEP
    LLMATCH = .TRUE.
    EXIT
  ENDIF
ENDDO

IF (.NOT. LLMATCH) CALL ABOR1(MYNAME//': No match.')

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:get_min',1,ZHOOK_HANDLE)

END SUBROUTINE GET_MIN
!-----------------------------------------------------------------------------

SUBROUTINE GET_PREDICTORS ( CDKEY, KNPARAM, &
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

INTEGER(KIND=JPIM) :: IBUFRID, JS
CHARACTER(LEN=8)   :: CLCOMPOID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:get_predictors',0,ZHOOK_HANDLE)

CALL DECODE_GROUPKEY (CDKEY, IBUFRID, CLCOMPOID)

KNPARAM=0

DO JS = 1, SIZE(YCONFIG)
  IF (YCONFIG(JS)%NBUFRID == IBUFRID .AND. YCONFIG(JS)%COMPOID == CLCOMPOID) THEN
    KNPARAM = YCONFIG(JS)%NPARAM
    IF (KNPARAM > 0) THEN
      KPREDCS(1:KNPARAM) = YCONFIG(JS)%NPREDCS(1:KNPARAM)
      PPARAMS(1:KNPARAM) = YCONFIG(JS)%ZPARAMS(1:KNPARAM)
    ENDIF 
    KCSTART = YCONFIG(JS)%NCSTART
    LDRESET = YCONFIG(JS)%LRESET
    PDFGDEP = YCONFIG(JS)%DFGDEP
    PQCPARMS(1:JPMXNQC)= YCONFIG(JS)%QCPARMS(1:JPMXNQC)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:get_predictors',1,ZHOOK_HANDLE)

END SUBROUTINE GET_PREDICTORS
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
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: KIX(KNG), KNG
CHARACTER(LEN=*)  , INTENT(IN) :: CDKEYS(KNG)

INTEGER(KIND=JPIM) :: IRET, ILEN, JG, INFO(1), JOBS
INTEGER(KIND=JPIM) :: IBUFRID, IBODY
REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE
CHARACTER(LEN=1)   :: COUT(8)
CHARACTER(LEN=8)   :: CLCOMPOID, CLCOMPOID_ODB

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:set_varbcix',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_GBRAD',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET
DO JG = 1, KNG

  CALL DECODE_GROUPKEY (CDKEYS(JG), IBUFRID, CLCOMPOID)

  DO JOBS = 1, ILEN

!   ODB source info needs to be converted from type real to character string.
    COUT = TRANSFER(ROBHDR(JOBS,MDB_SOURCE_AT_HDR),COUT)
    WRITE(CLCOMPOID_ODB,'(8a1)') COUT

    IF (ROBHDR(JOBS,MDB_SUBTYPE_AT_HDR) == IBUFRID .AND. CLCOMPOID_ODB == CLCOMPOID) THEN  

      DO IBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
        ROBODY(IBODY,MDB_VARBC_IX_AT_BODY) = KIX(JG)
      ENDDO

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_GBRAD',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VarBC_gbrad:set_varbcix',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SET_VARBCIX
!-----------------------------------------------------------------------------

END MODULE VARBC_GBRAD
