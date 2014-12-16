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

!------------------------------------------------------------------------

USE parkind1  , ONLY : JPIM, JPRB
USE yomhook   , ONLY : LHOOK, DR_HOOK
USE yomlun    , ONLY : NULOUT, NULNAM
USE yomancs   , ONLY : RMDI
USE yomvar    , ONLY : NFGFCLEN
USE varbc_pred, ONLY : NPREDCS_SFCOBS, NQCPARMS
USE varbc_table, ONLY: CSTART_ZERO
USE yomdb

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC lbc_sfcobs, lbc_ps, lbc_apd, lcoldstart_sfcobs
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
INTEGER(KIND=JPIM), PARAMETER :: MY_G_MDBSYPC= 4 ! ppcode position in GETSFCOBSID.SQL
INTEGER(KIND=JPIM), PARAMETER :: MY_G_MDBLAT = 5 ! lat    position in GETSFCOBSID.SQL
INTEGER(KIND=JPIM), PARAMETER :: MY_G_MDBLON = 6 ! lon    position in GETSFCOBSID.SQL
INTEGER(KIND=JPIM), PARAMETER :: MY_V_MDBSYPC= 4 ! ppcode position in VARBC_SFCOBS_ROBODY.SQL
INTEGER(KIND=JPIM), PARAMETER :: MY_V_MDBLAT = 6 ! lat    position in VARBC_SFCOBS_ROBHDR.SQL
INTEGER(KIND=JPIM), PARAMETER :: MY_V_MDBLON = 7 ! lon    position in VARBC_SFCOBS_ROBHDR.SQL


! Table for available statid/subtype
! -------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: len_statid = 8   ! length of station id string in ODB
TYPE type_sensors
  CHARACTER(LEN=len_statid) :: ccstatid 
  INTEGER(KIND=JPIM) :: nsubtype ! BUFR subtype
  INTEGER(KIND=JPIM) :: nvarno   ! variable number
  INTEGER(KIND=JPIM) :: nppcode  ! reporting code: 0=at sea-level 1=at station level
  INTEGER(KIND=JPIM) :: nlat     ! latitude in degrees
  INTEGER(KIND=JPIM) :: nlon     ! longitude in degrees
  LOGICAL :: llfixedstation
END TYPE type_sensors

INTEGER(KIND=JPIM), PARAMETER :: jpmxns = 200000   ! max number of station/subtype combinations
TYPE(type_sensors) :: YSENSORS(1:jpmxns)

INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = SIZE(NPREDCS_SFCOBS) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: jpmxnqc = NQCPARMS ! max number of quality control parameters

! Table for settings, by subtype only
! -----------------------------------
TYPE type_config
  CHARACTER(LEN=20)  :: name              ! instrument name
  INTEGER(KIND=JPIM) :: nsubtype          ! subtype
  LOGICAL            :: llfixedstation    ! whether we expect stations in this
                                          ! group to be at fixed locations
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
TYPE(type_config)  :: yconfig(1:23)
LOGICAL            :: lbc_sfcobs, &
                    & lcoldstart_sfcobs, &
                    & lbc_ps,        lbc_apd, &
                    & lbc_sfcobs1,   lbc_sfcobs3,   lbc_sfcobs9,   &
                    & lbc_sfcobs11,  lbc_sfcobs13,  lbc_sfcobs19,  &
                    & lbc_sfcobs110, lbc_sfcobs140, lbc_sfcobs256, &
                    & lbc_sfcobs257, lbc_sfcobs258, lbc_sfcobs260, &
                    & lbc_sfcobs261, lbc_sfcobs262, lbc_sfcobs263, &
                    & lbc_sfcobs21,  lbc_sfcobs22,  lbc_sfcobs23,  &
                    & lbc_sfcobs259, lbc_sfcobs264, lbc_sfcobs265, &
                    & lbc_sfcobs161, lbc_sfcobs164
INTEGER(KIND=JPIM) :: nbg_sfcobs_min, &
                    & nbg_sfcobs_ndays1,   nbg_sfcobs_ndays3,   nbg_sfcobs_ndays9,   &
                    & nbg_sfcobs_ndays11,  nbg_sfcobs_ndays13,  nbg_sfcobs_ndays19,  &
                    & nbg_sfcobs_ndays110, nbg_sfcobs_ndays140, nbg_sfcobs_ndays256, &
                    & nbg_sfcobs_ndays257, nbg_sfcobs_ndays258, nbg_sfcobs_ndays260, &
                    & nbg_sfcobs_ndays261, nbg_sfcobs_ndays262, nbg_sfcobs_ndays263, &
                    & nbg_sfcobs_ndays21,  nbg_sfcobs_ndays22,  nbg_sfcobs_ndays23,  &
                    & nbg_sfcobs_ndays259, nbg_sfcobs_ndays264, nbg_sfcobs_ndays265, &
                    & nbg_sfcobs_ndays161, nbg_sfcobs_ndays164
LOGICAL            :: lconst             ! Keep all VarBC parameters fixed
LOGICAL            :: lmode              ! Correct pdf mode rather than mean

NAMELIST /NAMVARBC_SFCOBS/ yconfig, &
                      & lcoldstart_sfcobs, &
                      & lbc_sfcobs1,   lbc_sfcobs3,   lbc_sfcobs9,   &
                      & lbc_sfcobs11,  lbc_sfcobs13,  lbc_sfcobs19,  &
                      & lbc_sfcobs110, lbc_sfcobs140, lbc_sfcobs256, &
                      & lbc_sfcobs257, lbc_sfcobs258, lbc_sfcobs260, &
                      & lbc_sfcobs261, lbc_sfcobs262, lbc_sfcobs263, &
                      & lbc_sfcobs21,  lbc_sfcobs22,  lbc_sfcobs23,  &
                      & lbc_sfcobs259, lbc_sfcobs264, lbc_sfcobs265, &
                      & lbc_sfcobs161, lbc_sfcobs164, &
                      & nbg_sfcobs_min, &
                      & nbg_sfcobs_ndays1,   nbg_sfcobs_ndays3,   nbg_sfcobs_ndays9,   &
                      & nbg_sfcobs_ndays11,  nbg_sfcobs_ndays13,  nbg_sfcobs_ndays19,  &
                      & nbg_sfcobs_ndays110, nbg_sfcobs_ndays140, nbg_sfcobs_ndays256, &
                      & nbg_sfcobs_ndays257, nbg_sfcobs_ndays258, nbg_sfcobs_ndays260, &
                      & nbg_sfcobs_ndays261, nbg_sfcobs_ndays262, nbg_sfcobs_ndays263, &
                      & nbg_sfcobs_ndays21,  nbg_sfcobs_ndays22,  nbg_sfcobs_ndays23,  &
                      & nbg_sfcobs_ndays259, nbg_sfcobs_ndays264, nbg_sfcobs_ndays265, &
                      & nbg_sfcobs_ndays161, nbg_sfcobs_ndays164, &
                      & lbc_ps, lbc_apd, &
                      & lconst, lmode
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
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: is, ic
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (config)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') myname//': Configuring surface observations VarBC'

DO is = 1, SIZE(yconfig,1)
  yconfig(is)%nparam       = 1  
  yconfig(is)%npredcs(:)   = NPREDCS_SFCOBS   ! available predictors for surface observations
  yconfig(is)%zparams(:)   = RMDI         ! a priori parameter estimates
  yconfig(is)%llconst(:)   = .false.      ! keep this parameter fixed
  yconfig(is)%ncstart      = CSTART_ZERO  ! cold start option
  yconfig(is)%llmode       = .false.      ! correct mode of pdf, rather than mean
  yconfig(is)%dfgdep       = 3000._JPRB   ! histogram range +/- 15 hPa
  yconfig(is)%qcparms      = (/99999.0_JPRB,3000.0_JPRB/)  ! quality control parameters
ENDDO

ic = 0

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_1'
yconfig(ic)%nsubtype = 1
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_3'
yconfig(ic)%nsubtype = 3
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_9'
yconfig(ic)%nsubtype = 9
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_11'
yconfig(ic)%nsubtype = 11
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_13'
yconfig(ic)%nsubtype = 13
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_19'
yconfig(ic)%nsubtype = 19
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_110'
yconfig(ic)%nsubtype = 110
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_140'
yconfig(ic)%nsubtype = 140
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_256'
yconfig(ic)%nsubtype = 256
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_257'
yconfig(ic)%nsubtype = 257
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_258'
yconfig(ic)%nsubtype = 258
yconfig(ic)%llfixedstation = .true.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_260'
yconfig(ic)%nsubtype = 260
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_261'
yconfig(ic)%nsubtype = 261
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_262'
yconfig(ic)%nsubtype = 262
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_263'
yconfig(ic)%nsubtype = 263
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_21'
yconfig(ic)%nsubtype = 21
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_22'
yconfig(ic)%nsubtype = 22
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_23'
yconfig(ic)%nsubtype = 23
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_259'
yconfig(ic)%nsubtype = 259
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_264'
yconfig(ic)%nsubtype = 264
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_265'
yconfig(ic)%nsubtype = 265
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_161'
yconfig(ic)%nsubtype = 161
yconfig(ic)%llfixedstation = .false.

ic = ic + 1
yconfig(ic)%name    = 'SUBTYPE_164'
yconfig(ic)%nsubtype = 164
yconfig(ic)%llfixedstation = .false.

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
lcoldstart_sfcobs = .false. ! If this is true, then force cold-start

! Switches by subtype:
! ------------------
lbc_sfcobs1       = .true.
lbc_sfcobs3       = .true.
lbc_sfcobs9       = .true.
lbc_sfcobs11      = .true.
lbc_sfcobs13      = .true.
lbc_sfcobs19      = .true.
lbc_sfcobs110     = .true.
lbc_sfcobs140     = .true.
lbc_sfcobs256     = .true.
lbc_sfcobs257     = .true.
lbc_sfcobs258     = .true.
lbc_sfcobs260     = .true.
lbc_sfcobs261     = .true.
lbc_sfcobs262     = .true.
lbc_sfcobs263     = .true.
lbc_sfcobs21      = .true.
lbc_sfcobs22      = .true.
lbc_sfcobs23      = .true.
lbc_sfcobs259     = .true.
lbc_sfcobs264     = .true.
lbc_sfcobs265     = .true.
lbc_sfcobs161     = .true.
lbc_sfcobs164     = .true.

! Background error parameters:
! ----------------------------

! Specify the minimum stifness, in number of observations:
nbg_sfcobs_min = 6

! For each subtype: one can make this stifness larger, 
! by specifying a minimum number of days:
nbg_sfcobs_ndays1   = 3
nbg_sfcobs_ndays3   = 3
nbg_sfcobs_ndays9   = 3
nbg_sfcobs_ndays11  = 3
nbg_sfcobs_ndays13  = 3
nbg_sfcobs_ndays19  = 3
nbg_sfcobs_ndays110 = 3
nbg_sfcobs_ndays140 = 3
nbg_sfcobs_ndays256 = 3
nbg_sfcobs_ndays257 = 3
nbg_sfcobs_ndays258 = 3
nbg_sfcobs_ndays260 = 3
nbg_sfcobs_ndays261 = 3
nbg_sfcobs_ndays262 = 3
nbg_sfcobs_ndays263 = 3
nbg_sfcobs_ndays21  = 3
nbg_sfcobs_ndays22  = 3
nbg_sfcobs_ndays23  = 3
nbg_sfcobs_ndays259 = 3
nbg_sfcobs_ndays264 = 3
nbg_sfcobs_ndays265 = 3
nbg_sfcobs_ndays161 = 3
nbg_sfcobs_ndays164 = 3

! Panic button:
! ------------
lbc_ps = .false.  ! If this is false then no variational surface pressure bias correction
lbc_apd = .false. ! If this is false then no variational APD bias correction

! All parameters constant:
! -----------------------
lconst = .false.

! Correct mode rather than mean:
! -----------------------------
lmode = .false.

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, first iteration'
CALL posnam(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)
      
! mapping between LBC_PS/LBC_APD and the various subtypes
!--------------------------------------------------------
ic = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs1      )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs3      )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs9      )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs11     )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs13     )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs19     )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_apd.AND. lbc_sfcobs110    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs140    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs256    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs257    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs258    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs260    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs261    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs262    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs263    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs21     )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs22     )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs23     )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs259    )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs264    )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs265    )) yconfig(ic)%nparam = 0    
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs161    )) yconfig(ic)%nparam = 0
ic = ic + 1
IF (.NOT. (lbc_ps .AND. lbc_sfcobs164    )) yconfig(ic)%nparam = 0

ic = 0
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays1      
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min   
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays3      
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays9      
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays11     
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays13     
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays19     
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays110    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays140    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays256    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays257    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays258    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays260    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays261    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays262    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays263    
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays21
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays22
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays23
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays259
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays264
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays265
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays161
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min
ic = ic + 1
yconfig(ic)%nbgstdv_ndays = nbg_sfcobs_ndays164
yconfig(ic)%nbgstdv_min   = nbg_sfcobs_min

DO is = 1, SIZE(yconfig,1)
  yconfig(is)%llconst(:) = lconst
  yconfig(is)%llmode     = lmode
ENDDO

! Override settings for individual predictors:
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_SFCOBS, second iteration'
CALL posnam(NULNAM,'NAMVARBC_SFCOBS')
READ(NULNAM,NAMVARBC_SFCOBS)

LBC_SFCOBS = LBC_PS .OR. LBC_APD

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE config
!-----------------------------------------------------------------------------

SUBROUTINE encode_groupkey (cdkey, &
  & cdstatid, ksubtype, kvarno, kppcode, llfixedstation, klat, klon)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: cdkey
CHARACTER(LEN=*)  , INTENT(IN)  :: cdstatid
INTEGER(KIND=JPIM), INTENT(IN)  :: ksubtype, kvarno, kppcode, klat, klon
LOGICAL           , INTENT(IN)  :: llfixedstation


REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',0,ZHOOK_HANDLE)

IF (llfixedstation) THEN
   ! we write F to indicate that this station is expected to remain Fixed
   WRITE(cdkey,'(a8,i3,i3,i1,a1,i3,i4)') cdstatid, ksubtype, kvarno, kppcode, 'F', klat, klon
ELSE
   ! we write M to indicate this station may be Moving
   WRITE(cdkey,'(a8,i3,i3,i1,a1)') cdstatid, ksubtype, kvarno, kppcode, 'M'
ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:ENCODE_GROUPKEY',1,ZHOOK_HANDLE)

END SUBROUTINE encode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE decode_groupkey (cdkey, &
     & cdstatid, ksubtype, kvarno, kppcode, llfixedstation, klat, klon)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of surface observations data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
CHARACTER(LEN=*)  , INTENT(OUT) :: cdstatid
INTEGER(KIND=JPIM), INTENT(OUT) :: ksubtype, kvarno, kppcode, klat, klon
LOGICAL           , INTENT(OUT) :: llfixedstation


REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=1):: clchar1

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:DECODE_GROUPKEY',0,ZHOOK_HANDLE)

READ(cdkey,'(a8,i3,i3,i1,a1)') cdstatid, ksubtype, kvarno, kppcode, clchar1

IF (clchar1=='F') THEN
   llfixedstation = .true.
   READ(cdkey,'(16x,i3,i4)') klat, klon
ELSE
   llfixedstation = .false.
   klat=-9999 ! assign numbers to avoid returning non-initialized values
   klon=-9999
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
LOGICAL :: llfixedstation
INTEGER(KIND=JPIM) :: isubtype, ivarno, ippcode, ilat, ilon, j, ilen
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GROUPDESCR',0,ZHOOK_HANDLE)

CALL decode_groupkey (cdkey, &
  & clstatid, isubtype, ivarno, ippcode, llfixedstation, ilat, ilon)

cldesc(:) = ' '

IF (llfixedstation) THEN
   WRITE(cldesc,'(a,4x,3a,i3,a,i3,a,i1,a,i3,a,i4)') 'SFCOBS', &
          & ' statid=', clstatid, ' subtype=', isubtype, &
          & ' varno=' , ivarno  , ' ppcode=' , ippcode , &
          & ' lat='   , ilat    , ' lon='    , ilon
ELSE
   WRITE(cldesc,'(a,4x,3a,i3,a,i3,a,i1)') 'SFCOBS', &
          & ' statid=', clstatid, ' subtype=', isubtype, &
          & ' varno=' , ivarno  , ' ppcode=' , ippcode
ENDIF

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
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: cdkeys(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: kng

CHARACTER(LEN=len_statid)   :: clstatid
INTEGER(KIND=JPIM) :: isubtype, ivarno, ippcode, ilat, ilon
LOGICAL            :: llfixedstation
INTEGER(KIND=JPIM) :: is, js, ins
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_groups)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') myname//': Looking for surface observations data groups..'

! Find all station/subtype combinations
! --------------------------------------
CALL find_sensors (ins)

! Return group descriptions for VarBC
! -----------------------------------
kng = 0
IF (lbc_sfcobs .AND. ins>0) THEN

  DO is = 1, ins  ! Look at each station/subtype

    clstatid      = YSENSORS(is)%ccstatid
    isubtype      = YSENSORS(is)%nsubtype
    ivarno        = YSENSORS(is)%nvarno
    ippcode       = YSENSORS(is)%nppcode
    llfixedstation = YSENSORS(is)%llfixedstation
    ilat          = YSENSORS(is)%nlat
    ilon          = YSENSORS(is)%nlon

    DO js = 1, size(yconfig)     
      IF (yconfig(js)%nsubtype==isubtype .AND. yconfig(js)%nparam>0) THEN 
        kng = kng + 1
        IF (kng>size(cdkeys)) CALL ABOR1(myname//': Insufficient allocation.')
        CALL encode_groupkey (cdkeys(kng), &
           & clstatid, isubtype, ivarno, ippcode, llfixedstation, ilat, ilon)
      ENDIF
    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i6,a)') myname//': ', kng, ' surface observations data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_GROUPS',1,ZHOOK_HANDLE)

END SUBROUTINE find_groups
!-----------------------------------------------------------------------------

SUBROUTINE find_sensors (kns)

INTEGER(KIND=JPIM), INTENT(OUT) :: kns

CHARACTER (LEN=len_statid) :: clstatid
INTEGER(KIND=JPIM) :: is, isubtype, ivarno, ippcode, ilat, ilon
LOGICAL            :: llf,llfixedstation
INTEGER(KIND=JPIM) :: iret, info(1), ic, j
REAL(KIND=JPRB)    :: zinfo(0)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_SENSORS',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(a)') &
 &   myname//': Checking ODB for available statid/subtype combinations'

CALL getdb('GETSFCOBSID', 0, iret, info, 0, zinfo, 0, &
          & -1, -1, -1, -1, -1, -1)  

ic = 0
DO is = 1, size(yconfig) ! For each subtype
  isubtype  = yconfig(is)%nsubtype
  llfixedstation = yconfig(is)%llfixedstation
  clstatid(:) = ' '
  DO j = 1, NROWS_ROBSU ! .. find all distinct statid's
    IF (ROBSU(j,MDB_CODETYPE_AT_HDR)/=isubtype) CYCLE
    ic = ic + 1
    clstatid  = TRANSFER(ROBSU(j,MDBSID), clstatid)
    IF (ic>jpmxns) THEN
      WRITE(NULOUT,'(" Insufficient allocation - increase jpmxns: ",i10)') jpmxns
      CALL FLUSH(NULOUT)
      CALL ABOR1(myname//': Insufficient allocation - increase jpmxns')
    ENDIF
    ivarno  = INT(ROBSU(j,MDBVNM      ))
    ippcode = INT(ROBSU(j,MY_G_MDBSYPC))
    ilat    = INT(ROBSU(j,MY_G_MDBLAT ))
    ilon    = INT(ROBSU(j,MY_G_MDBLON ))
    YSENSORS(ic)%ccstatid      = clstatid
    YSENSORS(ic)%nsubtype      = isubtype
    YSENSORS(ic)%nvarno        = ivarno
    YSENSORS(ic)%nppcode       = ippcode
    YSENSORS(ic)%llfixedstation = llfixedstation
    YSENSORS(ic)%nlat          = ilat ! only to be used if llfixedstation=true
    YSENSORS(ic)%nlon          = ilon ! only to be used if llfixedstation=true
  ENDDO
ENDDO
kns = ic

! check that all subtypes found in ODB are known
IF (ic/=NROWS_ROBSU) THEN
  WRITE(NULOUT,'(a)') myname//" Found unknown PS subtypes ... list follows below:"
  DO j = 1, NROWS_ROBSU
    isubtype = ROBSU(j,MDB_SUBTYPE_AT_HDR)
    llf = .false.
    DO is = 1, size(yconfig)
      llf = llf .or. (isubtype==yconfig(is)%nsubtype)
    ENDDO
    IF (.not.(llf)) WRITE(NULOUT,'(" Unknown subtype: ",i10)') isubtype
  ENDDO
  WRITE(NULOUT,'(a)') myname//" End of the list of unknown PS subtypes."
  CALL FLUSH(NULOUT)
  CALL ABOR1(myname//': Unknown sfc. obs. subtypes found - please update module varbc_sfcobs')
ENDIF

CALL putdb('GETSFCOBSID', 0, iret, info, 0, zinfo, 0)

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:FIND_SENSORS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE find_sensors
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

LOGICAL            :: llmatch, llfixedstation
CHARACTER(LEN=len_statid)   :: clstatid
INTEGER(KIND=JPIM) :: isubtype, ivarno, ippcode, ilat, ilon, js
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_PREDICTORS',0,ZHOOK_HANDLE)

CALL decode_groupkey (cdkey, &
  & clstatid, isubtype, ivarno, ippcode, llfixedstation, ilat, ilon)

llmatch = .false.
DO js = 1, size(yconfig)
  IF (yconfig(js)%nsubtype==isubtype) THEN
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
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: knparam
INTEGER(KIND=JPIM), INTENT(IN)  :: kcount
INTEGER(KIND=JPIM), INTENT(OUT) :: kbgstdv
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

INTEGER(KIND=JPIM) :: js, isubtype, ivarno, ippcode, ilat, ilon, ibg_eqv_obs
CHARACTER(LEN=len_statid) :: clstatid
REAL(KIND=JPRB)    :: ZHOOK_HANDLE, zcycles_per_day
LOGICAL            :: llmatch, llfixedstation

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_min)'

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:GET_MIN',0,ZHOOK_HANDLE)

! how many times the length of the 4dvar window in 24 hours
zcycles_per_day = 24.0_JPRB/REAL(NFGFCLEN,JPRB)

CALL decode_groupkey (cdkey, &
  & clstatid, isubtype, ivarno, ippcode, llfixedstation, ilat, ilon)

llmatch = .false.    
DO js = 1, size(yconfig)
  IF (yconfig(js)%nsubtype==isubtype) THEN
    ! the equivalent number of obs is the number of days specified in yconfig
    ! multiplied by the number of analysis cycles per day
    ! multiplied by the number of observations per analysis cycle
    ibg_eqv_obs = INT(REAL(yconfig(js)%nbgstdv_ndays*kcount,JPRB) * &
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
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kng
INTEGER(KIND=JPIM), INTENT(IN) :: kix(kng)
CHARACTER(LEN=*)  , INTENT(IN) :: cdkeys(kng)

INTEGER(KIND=JPIM) :: iret, ilen, jg, info(1), jobs, ibody
INTEGER(KIND=JPIM) :: isubtype, ivarno, ippcode, ilat, ilon
LOGICAL            :: llfixedstation
CHARACTER (LEN=len_statid) :: clstatid, clstid
REAL(KIND=JPRB)    :: zinfo(0), ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VARBC_SFCOBS:SET_VARBCIX',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_SFCOBS',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ilen = iret

DO jg = 1, kng

  CALL decode_groupkey (cdkeys(jg), &
    & clstatid, isubtype, ivarno, ippcode, llfixedstation, ilat, ilon)

  DO jobs = 1, ilen

    clstid    = TRANSFER(ROBHDR(jobs,MDBSID), clstid)

    IF (clstid                             == clstatid .AND. &
      & ROBHDR(jobs,MDB_CODETYPE_AT_HDR)    == isubtype .AND. &
      & (  ( .not.(llfixedstation) ) .OR. &
      &    ( INT(ROBHDR(jobs,MY_V_MDBLAT)) == ilat .AND. &
      &      INT(ROBHDR(jobs,MY_V_MDBLON)) == ilon ) ) .AND. &
      & MLNKH2B(jobs+1) > MLNKH2B(jobs) ) THEN

      DO ibody=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
        IF (ROBODY(ibody,MDBVNM)           == ivarno .AND. &
          & ROBODY(ibody,MY_V_MDBSYPC)     == ippcode) THEN 
          ROBODY(ibody,MDB_VARBC_IX_AT_BODY) = kix(jg)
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
