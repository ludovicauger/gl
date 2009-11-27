MODULE varbc_to3
!-----------------------------------------------------------------------
!   VARBC_TO3 - Module for variational bias correction (ozone data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (ozone data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!------------------------------------------------------------------------

USE parkind1  , ONLY : JPIM, JPRB
USE yomhook   , ONLY : LHOOK, DR_HOOK
USE yomlun    , ONLY : NULOUT, NULNAM
USE yomcoctp  , ONLY : NSTRO3
USE yomtvrad  , ONLY : SATREO3GRP_TABLE, NSATREO3GRP
USE varbc_pred, ONLY : NPREDCS_TO3
USE yomdb

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC lbc_to3
PUBLIC varbc_to3_config, varbc_to3_groups
PUBLIC varbc_to3_varbcix, varbc_to3_pred
PUBLIC varbc_to3_min, varbc_to3_groupdescr

INTERFACE varbc_to3_config
  MODULE PROCEDURE config
END INTERFACE varbc_to3_config

INTERFACE varbc_to3_groups
  MODULE PROCEDURE find_groups
END INTERFACE varbc_to3_groups

INTERFACE varbc_to3_groupdescr
  MODULE PROCEDURE groupdescr
END INTERFACE varbc_to3_groupdescr

INTERFACE varbc_to3_pred
  MODULE PROCEDURE get_predictors
END INTERFACE varbc_to3_pred

INTERFACE varbc_to3_varbcix
  MODULE PROCEDURE set_varbcix
END INTERFACE varbc_to3_varbcix

INTERFACE varbc_to3_min
  MODULE PROCEDURE get_min
END INTERFACE varbc_to3_min

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_TO3'

! Table for available satellite/sensor combinations 
! -------------------------------------------------
TYPE type_sensors
  INTEGER(KIND=JPIM) :: nbufrid 
  INTEGER(KIND=JPIM) :: nsensor 
  INTEGER(KIND=JPIM) :: nprod_type 
END TYPE type_sensors

INTEGER(KIND=JPIM), PARAMETER :: jpmxns = 100   ! max number of sat/sensor combinations
TYPE(type_sensors) :: YSENSORS(1:jpmxns)

INTEGER(KIND=JPIM), PARAMETER :: jpmxnl = 21    ! max number of layers per instrument
INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = SIZE(NPREDCS_TO3) ! max number of parameters per group

! Table for settings by instrument
! --------------------------------
TYPE type_config
  CHARACTER(LEN=20)  :: name              ! instrument name
  INTEGER(KIND=JPIM) :: nsensor           ! sensor id
  INTEGER(KIND=JPIM) :: nlayers           ! number of layers
  INTEGER(KIND=JPIM) :: nprod_type        ! product type
  REAL(KIND=JPRB)    :: press(jpmxnl)     ! layer edges
  INTEGER(KIND=JPIM) :: nparam            ! number of parameters
  INTEGER(KIND=JPIM) :: npredcs(jpmxnp)   ! list of predictors
  LOGICAL            :: llconst(jpmxnp)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: zparams(jpmxnp)   ! a priori parameter values
  REAL(KIND=JPRB)    :: dfgdep(jpmxnl)    ! histogram range, for estimating the mode
  INTEGER(KIND=JPIM) :: ncstart           ! cold start option
  INTEGER(KIND=JPIM) :: nbgstdv           ! eqv #obs for background constraint
  LOGICAL            :: lreset            ! flag to reset parameters
  LOGICAL            :: llmode            ! flag for mode correction
END TYPE type_config

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(type_config)  :: yconfig(1:11)
LOGICAL            :: lbc_to3
LOGICAL            :: lbc_toms, lbc_sbuv, lbc_gome, lbc_sciamachy, lbc_gomos, &
                    & lbc_mipas, lbc_seviri, lbc_omi, lbc_mls, lbc_gome2
INTEGER(KIND=JPIM) :: nbg_toms, nbg_sbuv, nbg_gome, nbg_sciamachy, nbg_gomos, &
                    & nbg_mipas, nbg_seviri, nbg_omi, nbg_mls, nbg_gome2
LOGICAL            :: lconst             ! Keep all VarBC parameters fixed
LOGICAL            :: lmode              ! Correct pdf mode rather than mean

NAMELIST /NAMVARBC_TO3/ yconfig, &
                      & lbc_to3, &
                      & lbc_toms, lbc_sbuv, lbc_gome, lbc_sciamachy, lbc_gomos, &
                      & lbc_mipas, lbc_seviri, lbc_omi, lbc_mls, lbc_gome2, &
                      & nbg_toms, nbg_sbuv, nbg_gome, nbg_sciamachy, nbg_gomos, &
                      & nbg_mipas, nbg_seviri, nbg_omi, nbg_mls, nbg_gome2, &
                      & lconst, lmode
!-----------------------------------------------------------------------

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE config

!-----------------------------------------------------------------------
!   config - Configure ozone VarBC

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

INTEGER(KIND=JPIM) :: is
REAL(KIND=JPRB)    :: zinfo(0), zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (config)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

WRITE(NULOUT,'(/,a)') myname//': Configuring ozone VarBC'

DO is = 1, SIZE(yconfig,1)
  yconfig(is)%nparam       = 2  
  yconfig(is)%npredcs(:)   = NPREDCS_TO3  ! available predictors for ozone 
  yconfig(is)%zparams(:)   = 0.0_JPRB     ! a priori parameter estimates
  yconfig(is)%llconst(:)   = .false.      ! keep this parameter fixed
  yconfig(is)%ncstart      = 2            ! cold start option
  yconfig(is)%nbgstdv      = 0            ! background error std dev parameter
  yconfig(is)%llmode       = .false.      ! correct mode of pdf, rather than mean
ENDDO

yconfig(1)%name    = 'TOMS'
yconfig(1)%nsensor = 431
yconfig(1)%nlayers = 1
yconfig(1)%nprod_type = 1
yconfig(1)%press(1) = 0.0_JPRB
yconfig(1)%dfgdep(1) = 1E-2_JPRB

yconfig(2)%name    = 'SBUV'
yconfig(2)%nsensor = 624
yconfig(2)%nlayers = 6
yconfig(2)%nprod_type = 1
yconfig(2)%press(1:6) = (/1583.0_JPRB, 792.0_JPRB, 396.0_JPRB, 198.0_JPRB, 99.0_JPRB, 12.0_JPRB/)
yconfig(2)%dfgdep(1:6) = (/1E-2_JPRB, 5E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 1E-4_JPRB, 1E-4_JPRB/)

yconfig(3)%name    = 'GOME'
yconfig(3)%nsensor = 170
yconfig(3)%nlayers = 15
yconfig(3)%nprod_type = 31
yconfig(3)%press(1:15) = (/42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB, 10.0_JPRB/)
yconfig(3)%dfgdep(1:15) = (/1E-2_JPRB, 5E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  2E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig(4)%name    = 'SCIAMACHY'
yconfig(4)%nsensor = 175
yconfig(4)%nlayers = 1
yconfig(4)%nprod_type = 11
yconfig(4)%press(1) = 0.0_JPRB
yconfig(4)%dfgdep(1) = 1E-2_JPRB

yconfig(5)%name    = 'GOMOS'
yconfig(5)%nsensor = 172
yconfig(5)%nlayers = 15
yconfig(5)%nprod_type = 4
yconfig(5)%press(1:15) = (/42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB, 10.0_JPRB/)
yconfig(5)%dfgdep(1:15) = (/1E-2_JPRB, 5E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  2E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig(6)%name    = 'MIPAS'
yconfig(6)%nsensor = 161
yconfig(6)%nlayers = 15
yconfig(6)%nprod_type = 1
yconfig(6)%press(1:15) = (/42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB, 10.0_JPRB/)
yconfig(6)%dfgdep(1:15) = (/1E-2_JPRB, 5E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  2E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig(7)%name    = 'SEVIRI'
yconfig(7)%nsensor = 207
yconfig(7)%nlayers = 1
yconfig(7)%nprod_type = 1
yconfig(7)%press(1) = 0.0_JPRB
yconfig(7)%dfgdep(1) = 1E-2_JPRB

yconfig(8)%name    = 'OMI'
yconfig(8)%nsensor = 394
yconfig(8)%nlayers = 1
yconfig(8)%nprod_type = 1
yconfig(8)%press(1) = 0.0_JPRB
yconfig(8)%dfgdep(1) = 1E-2_JPRB

yconfig(9)%name    = 'MLS'
yconfig(9)%nsensor = 387
yconfig(9)%nlayers = 21
yconfig(9)%nprod_type = 1
yconfig(9)%press(1:21) = (/21544.0_JPRB, 14678.0_JPRB, 10000.0_JPRB, 6813.0_JPRB,&
   & 4642.0_JPRB, 3162.0_JPRB, 2154.0_JPRB, 1468.0_JPRB, 1000.0_JPRB, 681.0_JPRB,&
   & 464.0_JPRB, 316.0_JPRB, 215.0_JPRB, 147.0_JPRB, 100.0_JPRB, 68.1_JPRB,&
   & 46.4_JPRB, 31.6_JPRB, 21.5_JPRB, 14.7_JPRB, 10.0_JPRB/)
yconfig(9)%dfgdep(1:21) = (/1E-2_JPRB, 2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  1E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, &
  &  5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig(10)%name    = 'GOME2'
yconfig(10)%nsensor = 220
yconfig(10)%nlayers = 1
yconfig(10)%nprod_type = 1
yconfig(10)%press(1) = 0.0_JPRB
yconfig(10)%dfgdep(1) = 1E-2_JPRB

yconfig(11)%name    = 'GOME'
yconfig(11)%nsensor = 170
yconfig(11)%nlayers = 1
yconfig(11)%nprod_type = 1
yconfig(11)%press(1) = 0.0_JPRB
yconfig(11)%dfgdep(1) = 1E-2_JPRB

! Switches by sensor:
! ------------------
lbc_toms      = .true. 
lbc_sbuv      = .false.        ! Use SBUV as anchor to VarBC
!lbc_sbuv      = .true. 
lbc_gome      = .true.
lbc_sciamachy = .true. 
lbc_gomos     = .true.
lbc_mipas     = .true. 
lbc_seviri    = .true. 
lbc_omi       = .true. 
lbc_mls       = .true. 
lbc_gome2     = .true.

! Background error parameters by sensor:
! -------------------------------------
nbg_toms      = 5000 
nbg_sbuv      = 5000 
nbg_gome      = 5000
nbg_sciamachy = 5000 
nbg_gomos     = 5000
nbg_mipas     = 5000 
nbg_seviri    = 5000 
nbg_omi       = 5000 
nbg_mls       = 5000 
nbg_gome2     = 5000

! Panic button:
! ------------
lbc_to3 = .true. ! If this is false then no ozone bias correction

! All parameters constant:
! -----------------------
lconst = .false.

! Correct mode rather than mean:
! -----------------------------
lmode = .false.

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TO3, first iteration'
CALL posnam(NULNAM,'NAMVARBC_TO3')
READ(NULNAM,NAMVARBC_TO3)
      
IF (.NOT. (lbc_to3 .AND. lbc_toms     )) yconfig( 1)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_sbuv     )) yconfig( 2)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_gome     )) yconfig( 3)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_sciamachy)) yconfig( 4)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_gomos    )) yconfig( 5)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_mipas    )) yconfig( 6)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_omi      )) yconfig( 7)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_seviri   )) yconfig( 8)%nparam = 0   
IF (.NOT. (lbc_to3 .AND. lbc_mls      )) yconfig( 9)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_gome2    )) yconfig(10)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_gome     )) yconfig(11)%nparam = 0    

yconfig( 1)%nbgstdv = nbg_toms     
yconfig( 2)%nbgstdv = nbg_sbuv     
yconfig( 3)%nbgstdv = nbg_gome     
yconfig( 4)%nbgstdv = nbg_sciamachy
yconfig( 5)%nbgstdv = nbg_gomos    
yconfig( 6)%nbgstdv = nbg_mipas    
yconfig( 7)%nbgstdv = nbg_seviri   
yconfig( 8)%nbgstdv = nbg_omi      
yconfig( 9)%nbgstdv = nbg_mls      
yconfig(10)%nbgstdv = nbg_gome2    
yconfig(11)%nbgstdv = nbg_gome    

DO is = 1, SIZE(yconfig,1)
  yconfig(is)%llconst(:) = lconst
  yconfig(is)%llmode     = lmode
ENDDO

! Override settings for individual layers/predictors:
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TO3, second iteration'
CALL posnam(NULNAM,'NAMVARBC_TO3')
READ(NULNAM,NAMVARBC_TO3)

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE config
!-----------------------------------------------------------------------------

SUBROUTINE encode_groupkey (cdkey, kbufrid, ksensor, klayer, kprod_type)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of ozone data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: kbufrid, ksensor, klayer, kprod_type

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (encode_groupkey)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

WRITE(cdkey,'(4(i0,x))') kbufrid, ksensor, klayer, kprod_type

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE encode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE decode_groupkey (cdkey, kbufrid, ksensor, klayer, kprod_type)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of ozone data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: kbufrid, ksensor, klayer, kprod_type

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (decode_groupkey)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

READ(cdkey,*) kbufrid, ksensor, klayer, kprod_type

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE decode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE groupdescr (cdkey, cdescr)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of ozone data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN)  :: cdkey
CHARACTER(LEN=*), INTENT(OUT) :: cdescr

CHARACTER(LEN=80)  :: cldesc
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, iprod_type, j, ilen
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, iprod_type)

! Fallback string

WRITE(cldesc,'(a,4x,4(a,i0))') 'ozone', &
          & ' satid=', ibufrid, ' sensor=', isensor, ' layer number=', ilayer,' prod type=', iprod_type

!! Try to get string from SATREO3GRP_TABLE


DO j = 1, NSATREO3GRP
  IF (SATREO3GRP_TABLE(j)%bufrid   /=ibufrid   ) CYCLE  
  IF (SATREO3GRP_TABLE(j)%sensor   /=isensor   ) CYCLE 
  IF (SATREO3GRP_TABLE(j)%prodtype /=iprod_type) CYCLE 

!  WRITE(cldesc,'(a,4x,a,4x,2(a,i0))') 'ozone', &
  WRITE(cldesc,'(a,4x,i0,4x,2(a,i0))') 'ozone', &
          & ibufrid, ' layer number =', ilayer , ' product type =', iprod_type
ENDDO

ilen = LEN(TRIM(cldesc))
IF (LEN(cdescr)<ilen) CALL ABOR1(myname//': Increase string length')

cdescr(1:ilen) = cldesc

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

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
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: cdkeys(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: kng

INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, iprod_type
INTEGER(KIND=JPIM) :: is, js, ins
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_groups)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

WRITE(NULOUT,'(a)') myname//': Looking for ozone data groups..'

! Find all satellite/sensor combinations for this codetype 
! --------------------------------------------------------
CALL find_sensors (ins)

! Return group descriptions for VarBC
! -----------------------------------
kng = 0
IF (lbc_to3 .AND. ins>0) THEN

  DO is = 1, ins  ! Look at each sensor

    ibufrid = YSENSORS(is)%nbufrid
    isensor = YSENSORS(is)%nsensor
    iprod_type = YSENSORS(is)%nprod_type
    DO js = 1, size(yconfig)     
      IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nprod_type==iprod_type &
       & .AND. yconfig(js)%nparam>0) THEN 
        DO ilayer = 1, yconfig(js)%nlayers  ! Bias correction for each layer 
          kng = kng + 1
          IF (kng>size(cdkeys)) CALL ABOR1(myname//': Insufficient allocation.')
          CALL encode_groupkey (cdkeys(kng), ibufrid, isensor, ilayer, iprod_type)
        ENDDO
      ENDIF
    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') myname//': ', kng, ' ozone data groups for VarBC'

ENDIF

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE find_groups
!-----------------------------------------------------------------------------

SUBROUTINE get_min ( cdkey, knparam, kbgstdv, pdfgdep )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of ozone data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: knparam
INTEGER(KIND=JPIM), INTENT(OUT) :: kbgstdv
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

INTEGER(KIND=JPIM) :: js, jl, ibufrid, isensor, ilayer, iprod_type
REAL(KIND=JPRB)    :: zhook_handle
LOGICAL            :: llmatch

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_min)'

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, iprod_type)

llmatch = .false.    
DO js = 1, size(yconfig)
  IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nprod_type==iprod_type) THEN
    kbgstdv = yconfig(js)%nbgstdv
    DO jl = 1, yconfig(js)%nlayers 
      IF (jl==ilayer) THEN
        pdfgdep = yconfig(js)%dfgdep(jl)
        llmatch = .true.
      ENDIF
    ENDDO
    EXIT
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE get_min
!-----------------------------------------------------------------------------

SUBROUTINE find_sensors (kns)

INTEGER(KIND=JPIM), INTENT(OUT) :: kns

INTEGER(KIND=JPIM) :: ibufrid, is, isensor, iprod_type, ipt
INTEGER(KIND=JPIM) :: iret, info(1), ic, j
REAL(KIND=JPRB)    :: zinfo(0)
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

WRITE(NULOUT,'(a)') &
 &   myname//': Checking ODB for available bufrid/sensor combinations'

CALL getdb('GETSATID_REO3', 0, iret, info, 0, zinfo, 0, &
          & -1, -1, -1, -1, -1, -1)  
! ROBSU(:,MDB_SATID_AT_SAT   ) contains bufrid
! ROBSU(:,MDBSSIA            ) contains sensor
! ROBSU(:,MDBRO3PT           ) contains product type

ic = 0
DO is = 1, size(yconfig) ! For each sensor, ..
  isensor = yconfig(is)%nsensor
  ipt     = yconfig(is)%nprod_type
  ibufrid = -1
  iprod_type = -1
  DO j = 1, NROWS_ROBSU ! .. find all distinct bufrid's
    IF (ROBSU(j,MDBSSIA            )/=isensor) CYCLE
    
!! The "IF ... CYCLE" below is redundant as GETSATID_REO3 extracts only data "WHERE codetype=$reo3" (i.e. 206)   
!    IF (ROBSU(j,MDB_CODETYPE_AT_HDR)/= NSTRO3) CYCLE
    IF (ROBSU(j,MDB_SATID_AT_SAT) == ibufrid .AND. ROBSU(j,MDBRO3PT) == iprod_type) CYCLE ! duplicate
    IF (ROBSU(j,MDBRO3PT) /= ipt ) CYCLE   ! avoid data type no longer available in ODB 
    ibufrid = ROBSU(j,MDB_SATID_AT_SAT)
    iprod_type = ROBSU(j,MDBRO3PT)   
    ic = ic + 1
    IF (ic>jpmxns) &
      & CALL ABOR1(myname//': Insufficient allocation - increase jpmxnsAT')
    YSENSORS(ic)%NBUFRID = ibufrid
    YSENSORS(ic)%NSENSOR = isensor
    YSENSORS(ic)%NPROD_TYPE = iprod_type
    WRITE(NULOUT,'(3(a,i0))') myname//': bufrid=', ibufrid, ' sensor=', isensor, ' prod_type=', iprod_type
  ENDDO
ENDDO
kns = ic

CALL putdb('GETSATID_REO3', 0, iret, info, 0, zinfo, 0)

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE find_sensors
!-----------------------------------------------------------------------------

SUBROUTINE get_predictors (cdkey, knparam, &
                         & kpredcs, pparams, ldreset, kcstart, pdfgdep)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: knparam, kcstart
LOGICAL           , INTENT(OUT) :: ldreset
INTEGER(KIND=JPIM), INTENT(OUT) :: kpredcs(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pparams(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_predictors)'

LOGICAL            :: llmatch
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, iprod_type, js, jl
REAL(KIND=JPRB)    :: zhook_handle

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, iprod_type)

llmatch = .false.
DO js = 1, size(yconfig)
  IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nprod_type==iprod_type) THEN
    knparam           = yconfig(js)%nparam
    kpredcs(1:knparam) = yconfig(js)%npredcs(1:knparam)
    pparams(1:knparam) = yconfig(js)%zparams(1:knparam) 
    kcstart           = yconfig(js)%ncstart
    ldreset           = yconfig(js)%lreset
    DO jl = 1, yconfig(js)%nlayers 
      IF (jl==ilayer) THEN
        pdfgdep = yconfig(js)%dfgdep(jl)
        llmatch   = .true.
      ENDIF
    ENDDO
    EXIT   
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE get_predictors
!-----------------------------------------------------------------------------

SUBROUTINE set_varbcix (cdkeys, kix, kng)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kix(kng), kng
CHARACTER(LEN=*)  , INTENT(IN) :: cdkeys(kng)

INTEGER(KIND=JPIM) :: iret, ilen, jg, info(1), jobs, jlev
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, iprod_type
REAL(KIND=JPRB)    :: zinfo(0), zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK(myname,0,zhook_handle)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_TO3',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ilen = iret
DO jg = 1, kng

  CALL decode_groupkey (cdkeys(jg), ibufrid, isensor, ilayer, iprod_type)

  DO jobs = 1, ilen

    IF (ROBHDR(jobs,MDB_SATID_AT_SAT) == ibufrid .AND. &
      & ROBHDR(jobs,MDBSSIA         ) == isensor  .AND. &
      & ROBHDR(jobs,MDBRO3PT        ) == iprod_type      ) THEN  

      DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1        
        IF (ROBODY(jlev,MDB_NLAYER_AT_BODY)==ilayer) THEN
          ROBODY(jlev,MDB_VARBC_IX_AT_BODY) = kix(jg)
        ENDIF
      ENDDO

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_TO3',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE set_varbcix
!-----------------------------------------------------------------------------

END MODULE VARBC_TO3
